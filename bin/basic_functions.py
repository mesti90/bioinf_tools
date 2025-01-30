#!/usr/bin/python

#Dockerfile: bioinf_base

import argparse, csv, subprocess, multiprocessing as mp, os, shutil, glob, time, logging, sys
from pathlib import Path
from itertools import *
from collections import *
import pandas as pd
import gzip
from Bio import SeqIO
import pdb



def convert_cmd_to_runcmd(cmd, container=None, bind = ["/node10_R10","/node8_R10", "/home", "/scratch"]):
	if isinstance(cmd, str):
		cmd = cmd.split()
	if container is not None:
		bind_option = ["-B", ",".join(bind)] if bind else []
		cmd = ["singularity", "-s", "-q", "exec"] + bind_option + [container]  + cmd
	return cmd

def run_command(cmd, container=None, bind=None, capture_stdout=False, capture_stderr=False, outfile=None, errfile=None, check_install=False):
	"""
	Prints and executes cmd. Supports capturing and saving stdout/stderr, and software existence checks.

	Parameters:
	- cmd (list or str): Command to execute.
	- container (str, optional): Singularity container file.
	- bind (list, optional): Directories to bind in the container.
	- capture_stdout (bool, optional): Capture only stdout.
	- capture_stderr (bool, optional): Capture only stderr.
	- outfile (str, optional): File to save stdout.
	- errfile (str, optional): File to save stderr.
	- check_install (bool, optional): If True, checks software installation instead of executing.

	Returns:
	- If `check_install=True`, returns `True` if the software is installed, else `False`.
	- If capturing output (`capture_stdout`, `capture_stderr`), returns either:
	  - `(stdout, stderr)` if both are captured.
	  - `stdout` if only `capture_stdout=True`.
	  - `stderr` if only `capture_stderr=True`.
	"""
	#Set default bind paths
	if container is not None and bind is None:
		bind = ["/node10_R10", "/node8_R10", "/home", "/scratch"]
		
	# Convert command to Singularity-compatible format if container is used
	runcmd = convert_cmd_to_runcmd(cmd, container, bind)
	msg(f"Executing: {'\t'.join(runcmd)}")
	
	# If checking installation, verify the container exists
	if check_install:
		if container and not os.path.isfile(container):
			print(f"{container} is not found, please double-check")
			return False
			
	try:
		# Open output/error files if provided
		out_handle = open(outfile, "w") if outfile else None
		err_handle = open(errfile, "w") if errfile else None
	
		# Ensure only requested outputs are captured
		stdout_capture = subprocess.PIPE if capture_stdout else None
		stderr_capture = subprocess.PIPE if capture_stderr else None
		
		result = subprocess.run(
			runcmd,
			check=True,
			text=True,
			stdout=out_handle if outfile else stdout_capture,
			stderr=err_handle if errfile else stderr_capture
		)
		
		if out_handle:
			out_handle.close()
		if err_handle:
			err_handle.close()
		
		# If checking installation, return success
		if check_install:
			return True

		# Return captured output if requested
		stdout_result = result.stdout.strip() if capture_stdout and result.stdout else None
		stderr_result = result.stderr.strip() if capture_stderr and result.stderr else None
		
		
		if capture_stdout and capture_stderr:
			return stdout_result, stderr_result
		elif capture_stdout:
			return stdout_result
		elif capture_stderr:
			return stderr_result
		
	except FileNotFoundError:
		message = f"{cmd[0]} is not installed"
		if container:
			message += " in container"
		print(message)
		return False if check_install else None

	except subprocess.CalledProcessError as e:
		msg(f"System command failed with error: {e}", log_level=logging.ERROR)
		stderr_result = e.stderr.strip() if e.stderr else None
		return False if check_install else stderr_result if capture_stderr else None
		
def check_install_general(software, args="", container = None):
	runcmd = [software] + args.split()
	return run_command(runcmd, container=container, check_install=True, capture_stdout=True, capture_stderr=True)

def read_cmd(cmd, container=None):
	"""
	Executes cmd and returns its output.

	Parameters:
	- cmd (list or str): Command to execute.
	- container (str, optional): Singularity container file.

	Returns:
	- str: The command's stdout output.
	"""
	return run_command(cmd, container=container, capture_stdout=True)




def mkdir_force(path):
	"""Creates a directory and all its parent dirs if they don't exist"""
	Path(path).mkdir(parents=True, exist_ok=True)


def msg(txt, onscreen=True, log_level=logging.INFO):
	"""Logs and prints txt. onscreen: whether to print the message to the console. log_level: logging.INFO or logging.ERROR"""
	logging.log(log_level, txt)
	if onscreen:
		print(f'{time.strftime("%H:%M:%S")} {txt}')

def init_logging(log_dir="Logging", log_level=logging.INFO):
	"""
	Initialize logging for the application.
	"""
	mkdir_force(log_dir, exist_ok=True)
	log_filename = os.path.join(log_dir, f"{Path(sys.argv[0]).stem}_{time.strftime('%Y%m%d%H%M%S')}.log")
	logging.basicConfig(
		format='%(asctime)s. %(levelname)s: %(message)s',
		filename=log_filename,
		level=logging.INFO,
		datefmt='%Y-%m-%d %H:%M:%S'
	)
	print(f"Run started, logging to {log_filename}")

def get_basename(f):
	"""Removes ".gz" and the last extension from the file name"""
	fname = f[:-3] if f.endswith(".gz") else f
	return Path(fname).stem

def smartfloat(x, default=0.0):
	'''Converts input to float; returns the default value on failure.'''
	try:
		return float(x)
	except (ValueError, TypeError):
		return 0.0

def open_file(filename, mode="rt"):
	"""
	Opens a file normally or as a gzip file based on its extension.
	
	Args:
		filename (str): The path to the file.
		mode (str): The mode in which to open the file. Defaults to 'rt'.
		
	Returns:
		file object: A file handle for reading or writing.
	"""
	if filename.endswith(".gz"):
		return gzip.open(filename, mode)
	return open(filename, mode)

def remove_gz(filename):
	"""Remove .gz from the end of the filename if present."""
	return filename[:-3] if filename.endswith(".gz") else filename

def gunzip(fname, target):
	mkdir_force(Path(target).parent)
	if not os.path.isfile(target):
		run_command(f"gunzip -c  {fname}", outfile=target)

def gzip(fname):
	f_gz = f"{fname}.gz"
	if not os.path.isfile(f_gz):
		run_command(f"gzip {f_gz}")


def create_paths(*args):
	for item in args:
		mkdir_force(item)


def get_file_content(filename):
	with open_file(filename) as f:
		return f.read().strip()

def read_oneliner_table(fname, sep="\t"):
	df = pd.read_csv(fname, sep=sep)
	return dict(zip(df.iloc[0], df.iloc[1]))

def filter_args(parser, args):
	'''Drop args which are not in the parser args'''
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

if __name__ == "__main__":
	init_logging()
	msg("Basic functions script initialized", onscreen=True)
