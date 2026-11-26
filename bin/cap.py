from basic_functions import *
import diamond_blastp
import os
import pandas as pd
import argparse


def summarize_results(raw_output, final_output, genome):
	"""Summarizes the DIAMOND blastp output to count cap5 and cap8 genes."""
	if not os.path.isfile(raw_output):
		#raise FileNotFoundError(f"Diamond output file {raw_output} not found.")
		msg(f"Diamond output file {raw_output} not found.", color=Color.RED)
		return
	
	with open(raw_output, "r") as f:
		genes = f.read().split(";")
	
	cap_genes = set()
	#cap_families = {"Cap5": set(), "Cap8": set()}
	
	for gene in genes:
		block = gene.split("|")
		cap_genes.add(block[2])
	
	
	#total_genes = len(cap_families)
	#cap5_count = len(cap_families['Cap5'])
	#cap8_count = len(cap_families['Cap8'])
	#total_count = cap5_count + cap8_count
	cap_type = []
	for key_gene in ["Cap5K", "Cap8I"]:
		if key_gene in cap_genes:
			cap_type.append(key_gene[:-1])
	cap_type = "|".join(cap_type) or "-"
		
	#if total_genes and min(cap5_count, cap8_count) / total_genes >= 0.8 and max(cap5_count, cap8_count) >= 3:
	#	if cap5_count > cap8_count:
	#		cap_type = "Cap5"
	#	else:
	#		cap_type = "Cap8"

	df = pd.DataFrame([["Cap5K" in cap_genes, "Cap8I" in cap_genes, cap_type]], columns=["Cap5K", "Cap8I", "Capsule type"])
	df.to_csv(final_output, sep="\t", index=False)



def main(args=None):
	pargs = diamond_blastp.parse_args(args)
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	diamond_output = f"temp/cap_genes/{pargs.genome}.cap.genelist.tsv"
	final_output = f"types/cap/{pargs.genome}.cap.tsv"
	mkdir_force(Path(final_output).parent)
	if os.path.isfile(final_output):
		msg(f"{final_output} exists, skip.", color=Color.GREEN)
		return
	if not os.path.isfile(diamond_output):
		args.extend(['-output',diamond_output])
		diamond_blastp.main(args)
	summarize_results(diamond_output, final_output, genome)

if __name__ == "__main__":
	main()
