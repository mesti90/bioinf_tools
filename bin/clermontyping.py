from basic_functions import *

import os
import shutil
import argparse
from pathlib import Path

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/clermontyping/<genome>.clermontyping.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default=temp/clermontyping")
	parser.add_argument("-container", help="Singularity container for executing script")
	args = filter_args(parser, args)
	return parser.parse_args(args)


def run_analysis(assembly, genome, container, workdir):
	os.makedirs(workdir, exist_ok=True)

	# Copy the FASTA file into the working directory (since script writes relative to it)
	rel_fasta = os.path.join(workdir, os.path.basename(assembly))
	if not os.path.islink(rel_fasta) and not os.path.exists(rel_fasta):
		os.symlink(os.path.abspath(assembly), rel_fasta)

	# Call the script from inside the working dir with the local FASTA filename
	cwd = os.getcwd()
	try:
		os.chdir(workdir)
		run_command(
			f"clermonTyping.sh --fasta {os.path.basename(rel_fasta)} --name {genome}",
			container=container,
		)
	except:
		pass
	finally:
		os.chdir(cwd)


def parse_raw(raw_result, output):
	with open(raw_result) as f:
		rdr = csv.reader(f, delimiter="\t")
		row = next(rdr)
	with open(output, "w") as g:
		g.write(row[4])
	msg(f"Ready with {output}")

def main(args=None):
	global pargs
	pargs = parse_args(args)
	##if not check_install(pargs.container):
	##	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else os.path.join("types","clermontyping",f"{genome}.clermontyping.tsv")
	tmpdir_base = pargs.tmp if pargs.tmp else os.path.join("temp","clermontyping")
	tmp_out = os.path.join(tmpdir_base, genome, f"{genome}_phylogroups.txt")

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {__name__}")
		return
	
	create_paths(tmpdir_base, Path(outfile).parent)
	
	if not os.path.isfile(tmp_out):
		run_analysis(pargs.assembly, genome, pargs.container, tmpdir_base)
	
	parse_raw(tmp_out, outfile)

if __name__ == "__main__":
	main()
