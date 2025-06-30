from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import csv

module_name = "kaptive"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be only fasta", required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/kaptive/<genome>.kaptive.tsv")
	parser.add_argument("-tmp", help="Temporary dir, default=temp/kaptive")
	parser.add_argument(
		"-db_path",
		help="Kaptive database path",
		default="/node8_R10/kintses_lab/databases/E_coli_genes/EC-K-typing/DB/EC-K-typing_group2and3_v1.3.gbk"
	)
	parser.add_argument(
		"-container",
		help="Singularity container for executing script",
		default="/node10_R10/vasarhelyib/docker/kaptive_container.sif"
	)
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(assembly, db_path, tmpdir, container):
	output_temp = f"{tmpdir}/{Path(assembly).name}.kaptive.temp.tsv"
	cmd = f"kaptive assembly {db_path} {assembly} -o {output_temp}"
	run_command(cmd, container)
	return output_temp

def parse_result(raw_file, outfile):
	df = pd.read_csv(raw_file, sep="\t").fillna("")
	# Extract the Best match type column
	types = set(
		[entry if entry and entry.lower() != "unknown" else "NA" for entry in df["Best match type"]]
	)
	# Remove empty or NA duplicates
	types = {t for t in types if t and not pd.isna(t)}
	if not types:
		types = {"NA"}
	# Join with |
	final_string = "|".join(sorted(types))
	with open(outfile, "w") as g:
		g.write(final_string + "\n")
	print(f"Ready with {outfile}")

def main(args=None):
	pargs = parse_args(args)
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/kaptive/{genome}.kaptive.tsv"
	tmpdir = pargs.tmp if pargs.tmp else "temp/kaptive"
	raw_temp = f"{tmpdir}/{genome}.kaptive.temp.tsv"

	# Skip processing if output already exists
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping kaptive")
		return

	create_paths(tmpdir, Path(outfile).parent)

	if not os.path.isfile(raw_temp):
		raw_temp = run_analysis(pargs.assembly, pargs.db_path, tmpdir, pargs.container)

	parse_result(raw_temp, outfile)

if __name__ == "__main__":
	main()
