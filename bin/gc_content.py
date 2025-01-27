from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-assembly", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-output", help="Output file, default: types/gc_content/<genome>.gc_content.tsv")
	return parser.parse_args(args)

def run_analysis(genome, assembly, gc_out_file):
	'''Calculates GC content of a genome assembly and writes to output file.'''
	comp = read_cmd(f"seqtk comp {assembly}").split("\n")
	total_length, total_gc = 0, 0
	for row in comp:
		block = row.split()
		total_length += int(block[1])
		total_gc += int(block[3]) + int(block[4])
	gc_content = total_gc / total_length if total_length else 0
	with open(gc_out_file,"w") as g:
		g.write(f"{gc_content:.3f}\n")
	msg(f"Ready with {gc_out_file}")


def read_output(outfile):
	return {"gc_content": get_file_content(outfile)}

def check_install():
	return check_install_general("seqtk")

def main(args=None):
	if not check_install():
		return
	pargs = parse_args(args)
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/gc_content/{genome}.gc_content.tsv"
	
	if os.path.isfile(outfile):
		msg(f"GC analysis for {genome} is already done, skipping")
		return
	
	create_paths(Path(outfile).parent)
	
	run_analysis(genome, pargs.assembly, outfile)

if __name__ == "__main__":
	main()
