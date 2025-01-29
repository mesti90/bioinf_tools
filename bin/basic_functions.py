#!/usr/bin/python

#Dockerfile: bioinf_base

import argparse, csv, subprocess, multiprocessing as mp, os, shutil, glob, time, logging, sys
from pathlib import Path
from itertools import *
from collections import *
import pandas as pd
import gzip
from Bio import SeqIO




def read_cmd(cmd, container = None):
	"""Executes cmd and returns its output"""
	msg(f"Executing {cmd}")
	try:
		result = subprocess.run(cmd, shell=True, text=True, capture_output=True, check=True)
		return result.stdout.strip()
	except subprocess.CalledProcessError as e:
		msg(f"Command failed with error: {e}", log_level=logging.ERROR)
		raise

def run_command(cmd, container = None, bind = ["/node10_R10","/node8_R10"], capture_output = False):
	"""Prints and executes cmd"""
	message = f"Executing {cmd}"
	if container is not None:
		message += f" within singularity container: {container}"
		bind_option = " ".join([f"--bind {host}:{container}" for host, container in binds])
		cmd = f"singularity exec {bind_option} {container} {cmd}"
	msg(message)
	try:
		result = subprocess.run(cmd, shell=True, check=True, text=True, capture_output=capture_output)
		if capture_output:
			return result.stdout.strip()
	except subprocess.CalledProcessError as e:
		msg(f"System command failed with error: {e}", log_level=logging.ERROR)
		raise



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

def check_install_general(software, args="", container = None):
	cmd = [software] + args.split()
	if container is not None:
		if not os.path.isfile(container):
			print(f"{container} is not found, please double check")
			return False
		cmd = ["singularity", "exec", container] + cmd
	try:
		result = subprocess.run([software] + args.split(), capture_output=True, text=True, check=True)
		return True
	except FileNotFoundError:
		message = f"{software} is not installed"
		if container:
			message += " in container"
		print(message)
		return False
	except subprocess.CalledProcessError as e:
		print(f"Error checking {software} installation: {e}")
		return False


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
