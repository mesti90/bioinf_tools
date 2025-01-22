from basic_functions import *

def parse_args():
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-g", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-a", help="Assembly file",required=True)
	parser.add_argument("-o", help="Output file, default: types/statN/<genome>.<Nval>.tsv")
	parser.add_argument("-N", help="N value to count")
	return parser.parse_args()

def calculate_N(fa, N, output):
	'''Calculates the length of the shortest contig for which longer or equal-length contigs cover at least N% of the assembly.'''
	
	# Convert N to a fraction if it's greater than 1
	if N > 1:
		N /= 100
	
	# Extract lengths of contigs and sort them in descending order
	with gzip.open(fa, "rt") as fa_file:
		lengths = sorted([len(rcd.seq) for rcd in SeqIO.parse(fa_file, "fasta")], reverse=True)
	total_length = sum(lengths)
	sub_length = 0
	res = ""
	for item in lengths:
		sub_length += item
		if sub_length / total_length >= N:
			res = item
			break
	with open(output, "w") as g:
		g.write(f"N{N}\n{res}\n")
	msg(f"Ready with {output}")



def main():
	pargs = parse_args()
	genome = pargs.g if pargs.g else get_basename(pargs.a)
	outfile = pargs.o if pargs.o else f"types/kraken/{genome}.kraken.tsv"
	mkdir_force(Path(outfile).parent)
	
	calculate_N(pargs.a, pargs.N, outfile)

if __name__ == "__main__":
	main()
