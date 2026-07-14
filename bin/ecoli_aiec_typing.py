#!/usr/bin/python3

from basic_functions import *
import os
import ast
import argparse
import pandas as pd

def parse_args(args=None):
	parser = argparse.ArgumentParser(description="Detect AA variants via diamond blastp and alignment")
	parser.add_argument("-variant_file", help="Input file: output of detect_protein_variants.py")
	parser.add_argument("-genome",help="Genome name")
	parser.add_argument("-rules", help="AIEC typing rules", default=['G73A', 'G73W', 'G73E', 'G73R', 'T158P', 'T158A', 'R166S', 'R166C', 'R166H'])
	parser.add_argument("-outfile",  help="TSV output file. Default: <genome>.aiec.tsv")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def check_aiec_rules(variant_file, rules, output):
	# write variant prevalence
	df = pd.read_csv(variant_file, sep="\t")
	aiec = 0
	if not df.empty:
		rule_columns = [f"fimH:{rule}" for rule in rules]
		_, row = next(df.iterrows())
		if any(row[col] == 1 for col in rule_columns):
			aiec = 1
	with open(output, "w") as f:
		f.write(f"{aiec}\n")
	

	

def main(args=None):
	args = parse_args(args)
	args.rules = ast.literal_eval(args.rules)
	outdir = os.path.join("types","aiec")
	create_paths(outdir)
	if not args.outfile:
		args.outfile = os.path.join(outdir, f"{args.genome}.aiec.tsv")
	
	if os.path.isfile(args.outfile):
		msg(f"{args.outfile} exists, skip {args.genome} AIEC typing",onscreen=True)
		return

	check_aiec_rules(args.variant_file, args.rules, args.outfile)
	msg(f"Ready with {args.outfile}")

if __name__ == "__main__":
	main()
