from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path
import importlib

module_name = "cardresblast"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/cardres/<genome>.cardres.tsv")
	parser.add_argument("-db_path", help="CardRes database path",default ="/node8_R10/kintses_lab/databases/cardres/v250128")
	parser.add_argument("-db_name", help="CardRes database name",default = "cardres.dmnd")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/diamond_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def install_database(db_path,db_name=None,container=None):
	"""Installs the CardRes database (Not fully implemented)."""
	msg("Not implemented yet - run download_and_merge_cardres.py3 from cardres_download")
	return
	try:
		tools_path = str(script_path.parent / "cardres_download/bin")
		download_and_merge_cardres = importlib.import_module("download_and_merge_cardres")
		download_and_merge_cardres.main() #TODO: Needs some further work, like adjusting database directories
	except Exception as e:
		msg(f"Error installing database: {e}", log_level=logging.ERROR)
		
def run_analysis(genome, assembly, db_path, db_name, outfile, threads, container):
	"""Runs DIAMOND blastp analysis using the CardRes database."""
	if os.path.isfile(outfile):
		msg(f"Output already exists: {outfile}. Skipping analysis.", log_level=logging.INFO)
		return
		
	db = os.path.join(db_path, db_name)
	result = run_command(f"diamond blastp -c1 --query {assembly} --db {db} --out {outfile} --sensitive --header --outfmt 6 qseqid sseqid length qlen slen qstart qend sstart send pident evalue bitscore qcovhsp scovhsp --query-cover 80 --query-gencode 11 --min-orf 1 --id 80 --threads 1 --quiet --max-target-seqs 1", container)
	
	#if result.stderr or "Error" in result.stdout:
	#	msg(f"DIAMOND blastp execution failed: {result.stderr or result.stdout}", log_level=logging.ERROR)
	#	raise RuntimeError("DIAMOND blastp execution failed.")


#TODO: Parse output: collect genes which are seen

def read_output(outfile):
	"""Reads the DIAMOND blastp output."""
	if not os.path.isfile(outfile):
		msg(f"Warning: Output file {outfile} not found.", log_level=logging.WARNING)
		return {}
	return read_oneliner_table(outfile)

def check_install(container):
	"""Checks if DIAMOND is installed inside the container."""
	return check_install_general("diamond", "help", container=container)

def main(args=None):
	"""Main function to execute CardResBlast analysis."""
	pargs = parse_args(args)
	#if not check_install(pargs.container):
	#	msg("Error: DIAMOND is not installed or not working.", log_level=logging.ERROR)
	#	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/cardres/{genome}.cardres.tsv"

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	create_paths(Path(outfile).parent, pargs.db_path)
	
	run_analysis(genome, pargs.assembly, pargs.db_path, pargs.db_name, outfile, pargs.threads, pargs.container)


if __name__ == "__main__":
	main()
