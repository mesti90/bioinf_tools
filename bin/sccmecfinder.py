from basic_functions import *

import os
import shutil
import argparse
from pathlib import Path

module_name = "sccmecfinder"

def parse_args(args=None):
	"""Parse command-line arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Must be a FASTA file.", required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/sccmecfinder/<genome>.sccmec.tsv")
	parser.add_argument("-tmp", help="Temporary directory, default=temp/sccmecfinder.<db>")
	parser.add_argument("-db_path", help="Database path", default="/node8_R10/kintses_lab/databases/sccmecfinder/sccmec_db")
	parser.add_argument("-container", help="Singularity container for executing script")
	parser.add_argument("-install_db", action="store_true", help="Install SCCmecFinder database")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def install_database(db_path=None, db_name="", container=None):
	"""Installs SCCmecFinder database from Bitbucket"""
	path_of_db = Path(db_path).absolute()
	try:
		if not os.path.isdir(path_of_db):
			run_command(f"git clone https://bitbucket.org/genomicepidemiology/sccmecfinder_db.git {path_of_db}")
		msg(f"SCCmecFinder database installed here: {path_of_db}")
	except Exception as e:
		msg(f"SCCmecFinder database error: {e}")

def run_analysis(assembly, tmpdir, db_path, container):
	db_path = os.path.abspath(db_path)
	assembly = os.path.abspath(assembly)
	tmpdir = os.path.abspath(tmpdir)
	if not db_path.endswith("/"):
		db_path = f"{db_path}/"
	cwd = os.getcwd()
	os.chdir(tmpdir)
	try:
		run_command(f"sccmecfinder -iDb {assembly} -iKm {assembly} -k 85 -l 90 -o results -d {tmpdir} -db_dir {db_path} -sc_dir /opt/sccmecfinder/script_dir -db_choice reference", container=container)
	except:
		pass
	finally:
		os.chdir(cwd)

def parse_raw_sccmecfinder(raw, outfile):
	"""Parses SCCmecFinder results and saves relevant data"""
	if not os.path.isfile(raw):
		msg(f"Raw results file {raw} not found.")
		return
	with open(raw, "r") as f:
		results = f.readlines()
	
	sccmec_types = [line.strip() for line in results if "Predicted SCCmec element" in line]
	output_data = "|".join(sccmec_types)

	with open(outfile, "w") as g:
		g.write(f"{output_data}\n")

def read_output(outfile):
	"""Reads output file content"""
	key = outfile.split(".")[-2]
	return {key: get_file_content(outfile)}

def check_install(container):
	return check_install_general("sccmecfinder", "-h", container=container)

def main(args=None):
	global pargs
	pargs = parse_args(args)


	if pargs.assembly.endswith(".gz"):
		msg(f"sccmecfinder accepts only unzipped assemblies")
		return

	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else os.path.join("types", "sccmecfinder", f"{genome}.sccmec.tsv")
	tmpdir = pargs.tmp if pargs.tmp else os.path.join("temp", "sccmecfinder", f"{genome}_sccmec")

	raw_result = os.path.join(tmpdir, "results.txt")

	# Skip processing if output already exists
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return

	create_paths(tmpdir, Path(outfile).parent)

	if not os.path.isfile(raw_result):
		run_analysis(pargs.assembly, tmpdir, pargs.db_path, pargs.container)

	parse_raw_sccmecfinder(raw_result, outfile)

if __name__ == "__main__":
	main()
