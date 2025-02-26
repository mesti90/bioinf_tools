from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path

module_name = "busco"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/busco/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/busco")
	parser.add_argument("-db_path", help="Busco download path",default = "busco")
	parser.add_argument("-db_name", help="Busco lineage name", required=True)
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/busco_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def install_database(db_path, db_name, container):
	"""Installs database if not already present"""
	db_dir = os.path.join(db_path, "lineages", db_name)
	if os.path.isdir(db_dir):
		msg(f"BUSCO database already installed here: {db_dir}", onscreen=True)
		return
	
	msg(f"Installing BUSCO database: {db_name} at {db_path}", log_level=logging.INFO)
	run_command(f"busco --download {db_name} --download_path {db_path}", container=container)
	
	if not os.path.isdir(db_dir):
		msg(f"BUSCO Error: Database {db_name} installation failed!", log_level=logging.ERROR)
		raise RuntimeError(f"Failed to install BUSCO database {db_name}.")
	


def run_analysis(genome, assembly, busco_final_out, container, db_path, db_name, tmpdir):
	"""Runs BUSCO analysis on the given assembly file."""
	busco_result = f"busco_{genome}"
	busco_resdir = os.path.join(tmpdir,busco_result)
	busco_out_file = os.path.join(busco_resdir,f"short_summary.specific.{db_name}.{busco_result}.txt")
	if os.path.isfile(busco_out_file) or os.path.isfile(busco_final_out):
		msg(f"BUSCO output for {genome} already exists, either {busco_out_file} or {busco_final_out} has been found. Skipping.", log_level=logging.INFO)
	else:
		msg(f"Running BUSCO for {genome}", log_level=logging.INFO)
		run_command(f"busco -f -q -i {assembly} -l {db_name} -m genome -o {busco_result} --download_path {db_path} --out_path {tmpdir} --offline", container=container)

	# Move output file if it exists
	if os.path.isfile(busco_out_file):
		shutil.move(busco_out_file, busco_final_out)
		msg(f"BUSCO analysis completed: {busco_final_out}", log_level=logging.INFO)
	else:
		msg(f"Error: BUSCO analysis for {genome} failed. No output found.", log_level=logging.ERROR)

def parse_busco(busco_raw, outfile): #TODO
	"""Parses the BUSCO summary file and extracts the completeness score."""
	if not os.path.isfile(busco_raw):
		msg(f"Error: BUSCO raw file {busco_raw} not found.", log_level=logging.ERROR)
		return
	
	try:
		completeness = None
		with open(busco_raw) as f:
			for line in f:
				line = line.strip()
				if line.startswith("C:"):
					completeness = line.split("[")[0].split(":")[1].strip("%")
					break

		if completeness is None:
			msg(f"Warning: No completeness score found in {busco_raw}.", log_level=logging.WARNING)
			completeness = "NA"

		with open(outfile, "w") as g:
			g.write(completeness)
	
	except Exception as e:
		msg(f"Error parsing BUSCO file {busco_raw}: {e}", log_level=logging.ERROR)


def read_output(outfile):
	"""Reads BUSCO output file and returns the completeness score as a dictionary."""
	return {"busco": get_file_content(outfile)}

def check_install(container):
	"""Checks if BUSCO is installed inside the container."""
	return check_install_general("busco", "-v", container=container)

def main(args=None):
	"""Main function to run BUSCO analysis."""
	pargs = parse_args(args)
	#if not check_install(pargs.container):
	#	return
	
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/busco/{genome}.busco.tsv"
	tmpfile = os.path.join(pargs.tmp, f"{genome}.busco.raw.txt")

	# Skip processing if output already exists
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	create_paths(pargs.tmp, Path(outfile).parent, pargs.db_path)
	
	if not os.path.isfile(tmpfile):
		run_analysis(genome, pargs.assembly, tmpfile, pargs.container, pargs.db_path, pargs.db_name, pargs.tmp)
	
	parse_busco(tmpfile, outfile)

if __name__ == "__main__":
	main()
