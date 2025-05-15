#!/usr/bin/python3

import os
import csv
import subprocess
import argparse
import tempfile
from Bio import SeqIO
import pandas as pd

def run_diamond(query_faa, ref_db, output_file, threads=1):
	cmd = ["diamond", "blastp","--query", query_faa,"--db", ref_db,"--out", output_file,"--outfmt", "6 qseqid sseqid pident length qstart qend sstart send bitscore qseq sseq","--max-target-seqs", "1","--threads", str(threads),"--quiet"]
	subprocess.run(" ".join(cmd), check=True, shell=True)

def run_mafft(fasta1, fasta2, out_file):
	with open(f"{out_file}.in", "w") as f:
		f.write(fasta1)
		f.write("\n")
		f.write(fasta2)
		f.flush()
	cmd = ["mafft", "--quiet", "--localpair", f"{out_file}.in"]
	with open(out_file, "w") as out:
		subprocess.run(" ".join(cmd), stdout=out, check=True, shell=True)

def parse_variant_string(v):
	if "del" in v:
		return v[:-6], int(v[1:-6])-1, "del"
	else:
		return v[0], int(v[1:-1])-1, v[-1]

def save_alignment_and_mutations(query_aln, ref_aln, aln_table_path, mutation_path, ref_start=1, variants=None, variant_output_path=None):
	ref_pos = ref_start - 1
	last_valid_pos = None
	pre_count = 0

	rows = []
	mutations = []
	variant_status = {v: 0 for v in variants} if variants else {}

	started = False
	i = 0
	while i < len(ref_aln):
		ref_aa = ref_aln[i]
		query_aa = query_aln[i]

		if ref_aa != "-":
			ref_pos += 1
			last_valid_pos = ref_pos
			pos_label = str(ref_pos)
		else:
			if last_valid_pos is not None:
				pos_label = str(last_valid_pos)
			else:
				pre_count += 1
				pos_label = f"pre{pre_count}"

		raws_entry = {"Pos": pos_label, "Ref": ref_aa, "Query": query_aa}
		rows.append(raws_entry)

		if not started:
			if ref_aa == "-":
				i += 1
				continue
			else:
				started = True

		if ref_aa != "-" and query_aa != "-" and ref_aa != query_aa:
			mutations.append([ref_pos, ref_aa, query_aa])
			for v in variant_status:
				exp_ref, exp_pos, exp_alt = parse_variant_string(v)
				if ref_pos == exp_pos and ref_aa == exp_ref and query_aa == exp_alt:
					variant_status[v] = 1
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
			ins_pos = last_valid_pos if last_valid_pos else ref_pos
			ins_seq = query_aa
			i += 1
			while i < len(ref_aln) and ref_aln[i] == "-" and query_aln[i] != "-":
				ins_seq += query_aln[i]
				i += 1
			mutations.append([ins_pos, "-", ins_seq])
		else:
			i += 1

	with open(aln_table_path, "w") as g:
		wtr = csv.DictWriter(g, delimiter="\t", fieldnames=["Pos", "Ref", "Query"])
		wtr.writeheader()
		wtr.writerows(rows)

	with open(mutation_path, "w") as f:
		f.write("Pos\tRef\tAlt\n")
		for m in mutations:
			f.write(f"{m[0]}\t{m[1]}\t{m[2]}\n")

	if variants and variant_output_path:
		with open(variant_output_path, "w") as f:
			f.write("Genome\t" + "\t".join(variants) + "\n")
			f.write("query\t" + "\t".join(str(variant_status[v]) for v in variants) + "\n")
		print(f"✅ Variant presence table written to {variant_output_path}")

	print(f"📄 Alignment saved to {aln_table_path}")
	print(f"🧬 Mutations written to {mutation_path}")

def parse_args():
	parser = argparse.ArgumentParser(description="Detect AA variants via diamond blastp and alignment")
	parser.add_argument("--orf", help="Protein FASTA of ORFs",default="SAMD00029171.DRR033870.faa")
	parser.add_argument("--gene", help="Reference gene FASTA or .dmnd",default="fimH.offset.faa")
	parser.add_argument("--variants", help="Variant list (e.g. A123T, L44del)",default="N70S,S78N")
	parser.add_argument("--output", default="variant_matrix.tsv", help="TSV output file")
	parser.add_argument("--threads", type=int, default=1)
	return parser.parse_args()

def main():
	args = parse_args()
	genome_name = os.path.splitext(os.path.basename(args.orf))[0]
	ref_name = os.path.splitext(os.path.basename(args.gene))[0]
	mutation_file = f"{genome_name}_{ref_name}.mutations.tsv"
	aln_file = f"{genome_name}_{ref_name}.aln.tsv"
	aln_path = f"{genome_name}_{ref_name}.aln.faa"
	variants = args.variants.split(",")

	ref_is_dmnd = args.gene.endswith(".dmnd")
	if not ref_is_dmnd and not os.path.isfile(f"{ref_name}.dmnd"):
		subprocess.run(["diamond", "makedb", "--in", args.gene, "-d", ref_name], check=True)
		db_path = ref_name
	else:
		db_path = args.gene

	blast_out = f"{genome_name}.blast.tsv"
	run_diamond(args.orf, db_path, blast_out, threads=args.threads)

	if not os.path.isfile(blast_out):
		print(f"❌ DIAMOND output not found: {blast_out}")
		for out in [mutation_file, aln_file, args.output]:
			with open(out, "w") as f:
				f.write("Missing\n")
		return

	with open(blast_out) as f:
		line = f.readline().strip().split("\t")
		if len(line) >= 2:
			orf_seqs = SeqIO.to_dict(SeqIO.parse(args.orf, "fasta"))
			ref_fasta = args.gene if args.gene.endswith(".faa") else f"{ref_name}.faa"
			ref_seqs = SeqIO.to_dict(SeqIO.parse(ref_fasta, "fasta"))

			query_fasta = f">query\n{orf_seqs[line[0]].seq}\n"
			subject_fasta = f">ref\n{ref_seqs[line[1]].seq}\n"
			run_mafft(query_fasta, subject_fasta, aln_path)
			records = [r.seq for r in SeqIO.parse(aln_path, "fasta")]
			if len(records) == 2:
				save_alignment_and_mutations(records[0], records[1], aln_file, mutation_file, ref_start=1, variants=variants, variant_output_path=args.output)

	print(f"✅ Completed processing {genome_name} against {ref_name}")

if __name__ == "__main__":
	main()
