#!/usr/bin/python3

from basic_functions import *
import os
import ast
import csv
import subprocess
import argparse
import tempfile
from Bio import SeqIO
import pandas as pd
import diamond_blastp

def parse_args(args=None):
	parser = argparse.ArgumentParser(description="Detect AA variants via diamond blastp and alignment")
	parser.add_argument("-orf", help="Protein FASTA of ORFs")
	parser.add_argument("-genome",help="Genome name")
	parser.add_argument("-gene", help="Reference gene name")
	parser.add_argument("-gene_seq", help="Reference gene FASTA")
	parser.add_argument("-db_name", help="Reference gene .dmnd")
	parser.add_argument("-db_path", help="Path of ref gene fasta and dmnd")
	parser.add_argument("-variants", help="Variant list (e.g. N70S,S78N)")
	parser.add_argument("-output",  help="TSV output file. Default: <genome>.<gene>.variants.tsv")
	parser.add_argument("-threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script")
	args = filter_args(parser, args)
	return parser.parse_args(args)

#def run_diamond(query_faa, ref_db, output_file, threads=1):
#	cmd = ["diamond", "blastp","--query", query_faa,"--db", ref_db,"--out", output_file,"--outfmt", "6 qseqid sseqid pident length qstart qend sstart send bitscore qseq sseq","--max-target-seqs", "1","--threads", str(threads),"--quiet"]
#	subprocess.run(" ".join(cmd), check=True, shell=True)

def run_mafft(in_fasta, out_file, container):
	run_command(f"mafft --quiet --localpair {in_fasta}", container=container, outfile=out_file)

def parse_variant_string(v):
	if "del" in v:
		return v[:-6], int(v[1:-6])-1, "del"
	else:
		return v[0], int(v[1:-1])-1, v[-1]

def save_alignment_and_mutations(query_aln, ref_aln, aln_table_path, mutation_path, ref_start=1):
	ref_pos = ref_start - 1
	last_valid_pos = None
	pre_count = 0

	rows = []
	aln_data = []
	mutations = []

	started = False
	i = 0
	while i < len(ref_aln):
		ref_aa, query_aa = ref_aln[i], query_aln[i]

		if ref_aa != "-":
			ref_pos += 1
			last_valid_pos = ref_pos
			pos_label = str(ref_pos)
		else:
			pos_label = str(last_valid_pos) if last_valid_pos else f"pre{pre_count}"
			pre_count += int(last_valid_pos is None)

		aln_data.append([pos_label, ref_aa, query_aa])

		if not started and ref_aa == "-":
			i += 1
			continue
		started = True

		if ref_aa != "-" and query_aa != "-" and ref_aa != query_aa:
			mutations.append([ref_pos, ref_aa, query_aa])
			i += 1

		elif ref_aa != "-" and query_aa == "-":
			del_start = ref_pos
			del_seq = ref_aa
			i += 1
			while i < len(ref_aln) and query_aln[i] == "-" and ref_aln[i] != "-":
				del_seq += ref_aln[i]
				ref_pos += 1
				i += 1
			mutations.append([del_start, del_seq, "del"])

		elif ref_aa == "-" and query_aa != "-":
			ins_pos = last_valid_pos or ref_pos
			ins_seq = query_aa
			i += 1
			while i < len(ref_aln) and ref_aln[i] == "-" and query_aln[i] != "-":
				ins_seq += query_aln[i]
				i += 1
			mutations.append([ins_pos, "-", ins_seq])
		else:
			i += 1
	
	pd.DataFrame(aln_data, columns=["Pos", "Ref", "Query"]).to_csv(aln_table_path, sep="\t", index=False)
	print(f"📄 Alignment saved to {aln_table_path}")
	pd.DataFrame(mutations, columns=["Pos", "Ref", "Alt"]).to_csv(mutation_path, sep="\t", index=False)
	print(f"🧬 Mutations written to {mutation_path}")
	
	

	
	

def parse_blast_file(blast_out, aln_path, aln_file, mutation_file,  gene_faa, ref_name, args):
	if not os.path.isfile(blast_out):
		print(f"❌ DIAMOND output not found: {blast_out}")
		for out in [mutation_file, aln_file, args.output]:
			with open(out, "w") as f:
				f.write("Missing\n")
		return
	else: 
		with open(blast_out) as f:
			rdr = csv.reader(f, delimiter="\t")
			for row in rdr:
				if not row or row[0].startswith("#") or len(row) < 2:
					continue
				orf_seqs = SeqIO.to_dict(SeqIO.parse(args.orf, "fasta"))
				ref_seqs = SeqIO.to_dict(SeqIO.parse(gene_faa, "fasta"))
				tmp_fa = f"{aln_path}.in"
				with open(tmp_fa, "w") as g:
					g.write(f">query\n{orf_seqs[row[0]].seq}\n>ref\n{ref_seqs[row[1]].seq}\n")
				run_mafft(tmp_fa, aln_path, container=args.container["mafft"])
				records = [r.seq for r in SeqIO.parse(aln_path, "fasta")]
				if len(records) == 2:
					save_alignment_and_mutations(records[0], records[1], aln_file, mutation_file, ref_start=1)
					msg(f"✅ Completed processing {args.genome} against {ref_name}. Results: {args.output}", onscreen=True)
					return

def read_variants(mutation_file, variants, gene_name, output):
	renamed_variants = {v: f"{gene_name}:{v}" for v in variants}
	outrow = {v: "Missing gene" for v  in renamed_variants.values()}
	renamed_variant_names = list(renamed_variants.values())
	if os.path.isfile(mutation_file):
		df = pd.read_csv(mutation_file, sep="\t")
		if set(df.columns) == set(["Ref","Pos","Alt"]):
			variant_list = ["".join([row["Ref"],str(row["Pos"]),row["Alt"]]) for _,row in df.iterrows()]
			for variant in variants:
				renamed_variant = renamed_variants[variant]
				if variant in variant_list:
					outrow[renamed_variant] = 1
				else:
					outrow[renamed_variant] = 0
	with open(output, "w") as g:
		wtr = csv.DictWriter(g, delimiter="\t", fieldnames=renamed_variant_names)
		wtr.writeheader()
		wtr.writerow(outrow)
		

def main(args=None):
	args = parse_args(args)
	args.container = ast.literal_eval(args.container)
	ref_name = args.gene
	gene_faa = os.path.join(args.db_path, args.gene_seq)
	tmpdir = os.path.join("temp",args.gene)
	outdir = os.path.join("types",args.gene)
	tmp_out_base = os.path.join(tmpdir,f"{args.genome}.{args.gene}")
	create_paths(tmpdir, outdir)
	
	if not args.output:
		args.output = os.path.join(outdir, f"{args.genome}.{args.gene}.variants.tsv")
	
	if os.path.isfile(args.output):
		msg(f"{args.output} exists, skip {args.gene} variant detection",onscreen=True)
		return
	
	mutation_file = f"{tmp_out_base}.mutations.tsv"
	aln_file = f"{tmp_out_base}.aln.tsv"
	aln_path = f"{tmp_out_base}.aln.faa"
	blast_out = f"{tmp_out_base}.blast.tsv"
	
	variants = args.variants.split(",")
	
	if not os.path.isfile(blast_out):
		diamond_blastp.run_analysis(args.genome, args.orf, args.db_path, args.db_name, blast_out, args.threads, args.container['diamond'])
	if not os.path.isfile(mutation_file):
		parse_blast_file(blast_out, aln_path, aln_file, mutation_file, gene_faa, ref_name, args)
	read_variants(mutation_file, variants, args.gene, args.output)

if __name__ == "__main__":
	main()
