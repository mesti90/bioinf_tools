#!/usr/bin/python

import argparse, csv, subprocess, multiprocessing as mp, os, shutil, glob, time, logging, sys
from pathlib import Path
from itertools import *
from collections import *
import pandas as pd


def read_cmd(cmd):
	"""Executes cmd and returns its output"""
	msg(cmd)
	return subprocess.check_output(cmd,shell=True,universal_newlines=True).strip()

def mkdir_force(path):
	Path(path).mkdir(parents=True, exist_ok=True)


def msg(txt, onscreen=True):
	"""Logs and prints txt"""
	logging.info(txt)
	if onscreen:
		print(f'{time.strftime("%H:%M:%S")} {txt}')

def sysexec(cmd):
	"""Prints and executes cmd
	msg(cmd)
	os.system(cmd)

def init_logging():
	"""
	Initialize logging for the application.
	"""
	log_dir = "Logging"
	os.makedirs(log_dir, exist_ok=True)
	log_filename = os.path.join(log_dir, os.path.basename(f"{__file__.replace('.py3', '')}.{time.strftime('%Y%m%d%H%M%S')}.log"))
	logging.basicConfig(
		format='%(asctime)s. %(levelname)s: %(message)s',
		filename=log_filename,
		level=logging.INFO,
		datefmt='%Y-%m-%d %H:%M:%S'
	)
	print(f"Run started, logging to {log_filename}")
	logging.info(f"Run started")
