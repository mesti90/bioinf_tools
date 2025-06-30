from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path
import numpy as np

module_name = "amrfinder"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be only fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/amrfinder/<genome>.amrfinder.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default=temp/amrfinder")
	parser.add_argument("-db_name", help="Amrfinder database (Escherichia etc.)", required=True)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/amr_1.0.sif")
	parser.add_argument("-threads", help="Thread number",default=1, type=int)
	args = filter_args(parser, args)
	return parser.parse_args(args)


def run_analysis(assembly, tmpdir, db_name, threads, amr_raw, container):
	run_command(f"amrfinder -n {assembly} -O {db_name} --threads {threads} -q -o {amr_raw}", container)

def parse_result(amr_raw, outfile):
	df = pd.read_csv(amr_raw, sep="\t").fillna("")
	categories = defaultdict(set)
	
	for _,row in df.iterrows():
		for categ in row["Subclass"].split("/"):
			categories[categ].add(row["Element symbol"])
	
	category_names = sorted(categories.keys())
	
	with open(outfile, "w") as g:
		wtr = csv.writer(g, delimiter="\t")
		wtr.writerow([categ.lower() for categ in category_names]  + ["all_subclasses"])
		wtr.writerow([";".join(categories[categ]) for categ in category_names] + [";".join(category_names).lower()])
	print(f"Ready with {outfile}")

def check_install(container):
	return check_install_general("amrfinder", "-h", container=container)


def main(args=None):
	pargs = parse_args(args)
	#if not check_install(container):
	#	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	amr_raw = f"types/amrfinder/{genome}.amrfinder.raw.tsv"
	outfile = pargs.output if pargs.output else f"types/amrfinder/{genome}.amrfinder.tsv"
	tmpdir = pargs.tmp if pargs.tmp else f"temp/amrfinder"

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping mlst")
		return
	
	create_paths(tmpdir, Path(outfile).parent, Path(amr_raw).parent)
	
	if not os.path.isfile(amr_raw):
		run_analysis(pargs.assembly, tmpdir, pargs.db_name, pargs.threads, amr_raw, pargs.container)
	
	parse_result(amr_raw, outfile)


if __name__ == "__main__":
	main()

