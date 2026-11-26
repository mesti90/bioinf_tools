#!/usr/bin/python

#Dockerfile: bioinf_base

import argparse, csv, subprocess, multiprocessing as mp, os, shutil, glob, time, logging, sys
from pathlib import Path
from itertools import *
from collections import *
import importlib
import pandas as pd
import gzip
from Bio import SeqIO
import pdb
import ast
import tempfile
import gc

def convert_cmd_to_runcmd(cmd, container=None, bind = None, singularity_cmd = "exec"):
	"""Converts a command into a Singularity-compatible format if a container is used."""
	if bind is None:
		bind = ["/node10_R10","/node8_R10",  "/scratch", "/node8_R10/tmp:/tmp", "/node11_data", "/home"]
	if isinstance(cmd, str):
		cmd = cmd.split()
	if container is not None:
		bind_option = ["-B", ",".join(bind)] if bind else []
		cmd = ["singularity", "-s", "-q", singularity_cmd, "--no-home"] + bind_option + [container]  + cmd
	return cmd


class CommandResult:
	"""Holds stdout and stderr from a command execution."""
	def __init__(self, stdout, stderr):
		self.stdout = stdout
		self.stderr = stderr

def run_command(cmd, container=None, bind=None, outfile=None, errfile=None, singularity_cmd="exec", onscreen=False, **kwargs):

	"""
	Prints and executes cmd, always capturing stdout and stderr.

	Parameters:
	- cmd (list or str): Command to execute.
	- container (str, optional): Singularity container file.
	- bind (list, optional): Directories to bind in the container.
	- outfile (str, optional): File to save stdout.
	- errfile (str, optional): File to save stderr.

	Returns:
	- (stdout, stderr): Both standard output and standard error as strings.
	"""
	# Set default bind paths if a container is used
	# Convert command to Singularity-compatible format if container is used
	runcmd = convert_cmd_to_runcmd(cmd, container, bind, singularity_cmd)
	msg(f"Executing: {' '.join(runcmd)}", onscreen=onscreen)
	stdout_result, stderr_result = "", ""
	singularity_tmpdir = None
	try:
		# Open output/error files if provided
		out_handle = open(outfile, "w") if outfile else subprocess.PIPE
		err_handle = open(errfile, "w") if errfile else subprocess.PIPE
		env = os.environ.copy()
		if container is not None:
			singularity_tmpdir = tempfile.mkdtemp(dir="/node10_R10/singularity_tmp")
			env["SINGULARITY_TMPDIR"] = singularity_tmpdir
			
		# Always capture both stdout and stderr
		result = subprocess.run(runcmd, check=True, text=True, stdout=out_handle,stderr=err_handle, env=env)

		# Close file handles if opened
		if outfile:
			out_handle.close()
		if errfile:
			err_handle.close()

		# Extract captured stdout and stderr
		stdout_result = result.stdout.strip() if result.stdout else ""
		stderr_result = result.stderr.strip() if result.stderr else ""

	except subprocess.CalledProcessError as e:
		msg(f"System command failed with error: {e}\nSTDERR: {e.stderr}", log_level=logging.ERROR, onscreen = True)
		stdout_result = e.stdout.strip() if e.stdout else ""
		stderr_result = e.stderr.strip() if e.stderr else ""

	if singularity_tmpdir is not None:
		try:
			shutil.rmtree(singularity_tmpdir, ignore_errors=True)
		except Exception as e:
			msg(f"Warning: failed to clean up {singularity_tmpdir}: {e}", onscreen=True)
	gc.collect()
	return CommandResult(stdout=stdout_result, stderr=stderr_result)



def check_install_general(software, args="", container=None, singularity_cmd="exec"):
	"""
	Checks if the given software is installed, optionally inside a Singularity container.

	Parameters:
	- software (str): The software to check.
	- args (str, optional): Additional arguments for the software command.
	- container (str, optional): Singularity container file.

	Returns:
	- True if the software is installed, False otherwise.
	"""
	runcmd = [software] + args.split()
	
	try:
		# Run the command and capture both stdout & stderr
		run_command(runcmd, container=container, singularity_cmd=singularity_cmd)
		return True
	
	except subprocess.CalledProcessError:
		return False



def mkdir_force(path):
	"""Creates a directory and all its parent dirs if they don't exist"""
	Path(path).mkdir(parents=True, exist_ok=True)


class Color:
	"""ANSI color codes for console output."""
	RESET = "\033[0m"
	RED = "31"
	GREEN = "32"
	YELLOW = "33"
	BLUE = "34"
	MAGENTA = "35"
	CYAN = "36"
	WHITE = "37"
	BRIGHT_RED = "91"
	BRIGHT_GREEN = "92"
	BRIGHT_YELLOW = "93"
	BRIGHT_BLUE = "94"
	BRIGHT_MAGENTA = "95"
	BRIGHT_CYAN = "96"
	BRIGHT_WHITE = "97"

def msg(txt, onscreen=False, log_level=logging.INFO, color=None):
	"""Logs and prints txt. onscreen: whether to print the message to the console. log_level: logging.INFO or logging.ERROR"""
	logging.log(log_level, txt)
	if color:
		onscreen = True
	if onscreen:
		color_code = f"\033[{color}m" if color else ""
		reset_code = Color.RESET
		print(f'{color_code}{time.strftime("%H:%M:%S")} {txt}{reset_code}')

def init_logging(log_dir="Logging", log_level=logging.INFO):
	"""
	Initialize logging for the application.
	"""
	mkdir_force(log_dir)
	log_filename = os.path.join(log_dir, f"{Path(sys.argv[0]).stem}_{time.strftime('%Y%m%d%H%M%S')}.log")
	logging.basicConfig(format='%(asctime)s. %(levelname)s: %(message)s', filename=log_filename, level=logging.INFO, datefmt='%Y-%m-%d %H:%M:%S')
	msg(f"Run started, logging to {log_filename}")

def get_basename(f):
	"""Removes ".gz" and the last extension from the file name"""
	return Path(f[:-3] if f.endswith(".gz") else f).stem

def smartfloat(x, default=0.0):
	'''Converts input to float; returns the default value on failure.'''
	try:
		return float(x)
	except (ValueError, TypeError):
		return default

def open_file(filename, mode="rt"):
	"""Opens a file normally or as a gzip file based on its extension."""
	if filename.endswith(".gz"):
		return gzip.open(filename, mode)
	return open(filename, mode)

def remove_gz(filename):
	"""Remove .gz from the end of the filename if present."""
	return filename[:-3] if filename.endswith(".gz") else filename

def check_gz_integrity(gz):
	"""Checks the integrity of a gzip file using gzip -t."""
	if not os.path.isfile(gz):
		msg(f"ERROR: {gz} does not exist", log_level=logging.ERROR)
		return False

	cmd = ["gzip", "-t", gz]
	res = run_command(cmd).stdout.strip()

	if res == "":
		msg(f"{gz} is OK")
		return True
	else:
		msg(f"ERROR: {gz} is corrupt", log_level=logging.ERROR)
		return False

def gunzip(fname, target):
	"""Decompresses a .gz file into a target file."""
	mkdir_force(Path(target).parent)
	if not os.path.isfile(target):
		run_command(f"gunzip -c  {fname}", outfile=target)

def compress_gzip(fname):
	"""Compresses a file using gzip."""
	f_gz = f"{fname}.gz"
	if not os.path.isfile(f_gz):
		run_command(f"gzip {f_gz}")


def create_paths(*args):
	"""Creates multiple directories."""
	for item in args:
		mkdir_force(item)


def get_file_content(filename):
	"""Reads and returns the content of a file."""
	if not os.path.isfile(filename):
		result = "NA"
	with open_file(filename) as f:
		result = f.read().strip()
		if result == "":
			result = "NA"
	return result

def safe_isnan(value):
	try:
		return np.isnan(value)
	except Exception:
		return False

def read_oneliner_table(fname, sep="\t"):
	"""Reads a one-liner table into a dictionary."""
	outdict = OrderedDict()
	try:
		if os.path.exists(fname) and os.path.getsize(fname):
			df = pd.read_csv(fname, sep=sep, header=None)
			if len(df) >= 2:
				outdict = OrderedDict(zip(df.iloc[0], df.iloc[1]))
	except:
		pass
	for key, value in outdict.items():
		if value in ["", "nan"] or safe_isnan(value):
			outdict[key] = "NA"
	return outdict

def filter_args(parser, args):
	"""Filters out command-line arguments not recognized by the parser."""
	if args is None:
		return args
	
	valid_args = {action.option_strings[0] for action in parser._actions if action.option_strings}
	
	filtered_args = []
	skip_next = False  # Used to handle key-value pairs
	
	args = list(map(str, args))
	
	for i, arg in enumerate(args):
		if skip_next:
			skip_next = False
			continue

		if arg in valid_args:
			filtered_args.append(arg)  # Add valid flag
			if ((i + 1) < len(args)) and (not args[i + 1].startswith('-')):
				filtered_args.append(args[i + 1])
				skip_next = True  # Skip next iteration since we added value
	return filtered_args


class BaseAnalysis:
	"""Base class for analysis scripts to avoid redundancy and enforce a structured approach."""

	def __init__(self, module_name):
		self.module_name = module_name
		self.pargs = None

	def parse_args(self, args=None):
		"""Common argument parser for all analysis scripts."""
		parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
		parser.add_argument("-assembly", help="Assembly file (FASTA format required)", required=True)
		parser.add_argument("-genome", help="Genome name (default: derived from assembly filename)")
		parser.add_argument("-output", help=f"Output file (default: results/{self.module_name}/<genome>.{self.module_name}.tsv)")
		parser.add_argument("-tmp", help=f"Temporary directory (default: temp/{self.module_name}/<genome>)")
		self.add_custom_arguments(parser)
		args = filter_args(parser, args)
		parsed_args = parser.parse_args(args)

		# Set default values based on the module name
		genome = parsed_args.genome if parsed_args.genome else get_basename(parsed_args.assembly)
		parsed_args.output = parsed_args.output or f"results/{self.module_name}/{genome}.{self.module_name}.tsv"
		parsed_args.tmp = parsed_args.tmp or f"temp/{self.module_name}/{genome}"

		return parsed_args

	def add_custom_arguments(self, parser):
		"""Child classes can extend this method to add custom parameters."""
		pass

	def run_analysis(self):
		"""Runs the specific analysis (must be implemented in child classes)."""
		raise NotImplementedError("Child class must implement `run_analysis` method.")

	def main(self, args=None):
		"""Main function to manage execution flow."""
		self.pargs = self.parse_args(args)

		# Ensure required directories exist
		create_paths(Path(self.pargs.output).parent, self.pargs.tmp)

		# Skip if output already exists
		if os.path.isfile(self.pargs.output):
			msg(f"{self.pargs.output} exists, skipping {self.module_name}")
			return

		self.run_analysis()

if __name__ == "__main__":
	init_logging()
	msg("Basic functions script initialized", onscreen=True)
