from basic_functions import *

def parse_args():
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-g", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-a", help="Assembly file",required=True)
	parser.add_argument("-o", help="Output file, default: types/gc_content/<genome>.gc_content.tsv")
	return parser.parse_args()

def gc_content(genome: str, assembly: str, gc_out_file: str) -> None:
	'''Calculates GC content of a genome assembly and writes to output file.'''
	if os.path.isfile(gc_out_file):
		msg(f"GC analysis for {genome} is already done, skipping")
		return
	if not os.path.isfile(assembly):
		msg(f"ERROR: GC analysis of {assembly} went wrong, non-existing file")
		return
	comp = read_cmd(f"seqtk comp {assembly}").split("\n")
	total_length, total_gc = 0, 0
	for row in comp:
		block = row.split()
		total_length += int(block[1])
		total_gc += int(block[3]) + int(block[4])
	gc_content = total_gc / total_length if total_length else 0
	with open(gc_out_file,"w") as g:
		g.write(f"{gc_content:.3f}\n")

def read_gc_content(genome: str) -> dict:
	'''Reads the GC content from a specified file. Returns None if the file does not exist.'''
	gc_out_file = os.path.join(config["gc_out"],f"{genome}.gc_content.tsv")
	if os.path.isfile(gc_out_file):
		gc = open(gc_out_file).read().strip()
	else:
		gc = None
	return {"gc_content": gc}

def main():
	pargs = parse_args()
	genome = pargs.g if pargs.g else get_basename(pargs.a)
	outfile = pargs.o if pargs.o else f"types/gc_content/{genome}.gc_content.tsv"
	mkdir_force(Path(outfile).parent)
	
	calculate_N(pargs.a, pargs.N, outfile)

if __name__ == "__main__":
	main()
