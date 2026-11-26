from basic_functions import *
import importlib
import os
import shutil
import argparse
from pathlib import Path
from Bio import SeqIO

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: proteins/<genome>.faa")
	parser.add_argument("-threads", help="Number of threads", default=1, type=int)
	parser.add_argument("-container", help="Singularity container for executing script",default= "/node10_R10/vasarhelyib/containers/staphb-emboss.6.6.0.sif")
	parser.add_argument("-maxsize", help="Maximum nt size of ORF, passed to getorf", default=90000, type=int)
	parser.add_argument("-max_ambig", help="Maximum ratio of ambiguous AAs (something between 0 and 1", default=0.01, type=float)
	args = filter_args(parser, args)
	return parser.parse_args(args)

	
def run_analysis(assembly, outfile, container):
	if not os.path.isfile(outfile):
		run_command(f"getorf {assembly} {outfile} -find 1", container = container)

def check_install(container):
	return check_install_general("getorf", "-h", container=container)

def main(args=None):
	pargs = parse_args(args)
	#if not check_install(pargs.container):
	#	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"proteins/{genome}.faa.gz"
	outfile_unzipped = outfile.rsplit(".", 1)[0] if outfile.endswith(".gz") else outfile

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping ORF prediction")
		return
		
	create_paths(Path(outfile).parent)
	
	if not os.path.isfile(outfile_unzipped):
		run_analysis(pargs.assembly, outfile, pargs.container)
	
	##compress_gzip(outfile_unzipped)

if __name__ == "__main__":
	main()
