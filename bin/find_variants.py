import os
import ast
import pandas as pd
from pathlib import Path
from Bio import SeqIO
from diamond_blastp import parse_args as parse_diamond_args, run_analysis
from basic_functions import *

def parse_args(args=None):
	from argparse import ArgumentParser
	# Extend diamond_blastp arguments with variant-specific ones
	pargs = parse_diamond_args(args)

	parser = ArgumentParser()
	parser.add_argument("-variants", required=True, help="Text file with AA variants (e.g., A123T)")
	new_args = parser.parse_known_args(args)[0]

	pargs.variants = new_args.variants
	return pargs

def get_best_hit_sequence(blast_result_file, protein_fasta):
	columns = [
		"qseqid", "sseqid", "length", "qlen", "slen",
		"qstart", "qend", "sstart", "send",
		"pident", "evalue", "bitscore", "qcovhsp", "scovhsp"
	]
	try:
		df = pd.read_csv(blast_result_file, sep="\t", header=None, names=columns)
	except Exception as e:
		return None, f"Failed to parse DIAMOND output: {e}"

	if df.empty:
		return None, "No DIAMOND hits found."

	best_id = df.iloc[0]["sseqid"]

	for record in SeqIO.parse(protein_fasta, "fasta"):
		if record.id == best_id or best_id in record.description:
			return str(record.seq), f"Match found: {best_id}"

	return None, f"No matching protein '{best_id}' found in the ORFs."

def check_variant_presence(seq, variant):
	ref, pos, alt = variant[0], int(variant[1:-1]), variant[-1]
	if pos > len(seq):
		return 0
	return int(seq[pos - 1] == alt)

def main():
	args = parse_args()
	args.container = ast.literal_eval(args.container) if isinstance(args.container, str) else args.container

	genome = args.genome if args.genome else get_basename(args.assembly)
	db_name = Path(args.db_name).stem
	raw_out = f"temp/{db_name}/{genome}.{db_name}.tsv"

	create_paths(Path(args.output).parent, args.db_path, Path(raw_out).parent)

	if not os.path.isfile(raw_out):
		run_analysis(
			genome=genome,
			assembly=args.assembly,
			db_path=args.db_path,
			db_name=args.db_name,
			outfile=raw_out,
			threads=args.threads,
			container=args.container.get("diamond")
		)

	aa_seq, status_msg = get_best_hit_sequence(raw_out, args.assembly)
	msg(status_msg)

	with open(args.variants) as f:
		variants = [line.strip() for line in f if line.strip()]

	presence_dict = {
		var: check_variant_presence(aa_seq, var) if aa_seq else 0
		for var in variants
	}

	df = pd.DataFrame.from_dict(presence_dict, orient="index", columns=[genome])
	df.index.name = "Variant"
	df.to_csv(args.output, sep="\t")

	msg(f"✅ Presence/absence table written: {args.output}")

if __name__ == "__main__":
	main()
