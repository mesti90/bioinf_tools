from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path

module_name = "calculate_N"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-assembly", help="Assembly file.  Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-output", help="Output file, default: types/statN/<genome>.<Nval>.tsv")
	parser.add_argument("-N", help="N value to count", required=True, type=int)
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(fa, N, output):
	'''Calculates the length of the shortest contig for which longer or equal-length contigs cover at least N% of the assembly.'''
	
	# Extract lengths of contigs and sort them in descending order
	with open_file(fa) as fa_file:
		lengths = sorted([len(rcd.seq) for rcd in SeqIO.parse(fa_file, "fasta")], reverse=True)
	total_length = sum(lengths)
	sub_length = 0
	res = ""
	for item in lengths:
		sub_length += item
		if sub_length / total_length >= N / 100:
			res = item
			break
	with open(output, "w") as g:
		g.write(f"{res}\n")
	msg(f"Ready with {output}")

def read_output(output):
	key = output.split(".")[-2]
	return {key: get_file_content(output)}


def main(args=None):
	pargs = parse_args(args)
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/statN/{genome}.N{pargs.N}.tsv"
	
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping N value calculation for N={pargs.N}")
		return
	
	create_paths(Path(outfile).parent)
	
	run_analysis(pargs.assembly, pargs.N, outfile)

if __name__ == "__main__":
	main()
