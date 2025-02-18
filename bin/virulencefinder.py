from basic_functions import *

module_name = "virulencefinder"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/virulencefinder/<genome>.virulencefinder.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default: temp/virulencefinder/<genome>_virulencefinder")
	parser.add_argument("-db_name", help="Virulencefinder database name (db path is hardcoded in virulencefinder)",default="virulence_ecoli")
	parser.add_argument("-container", default="/node8_R10/vasarhelyib/containers/mesti90-virulencefinder.1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(assembly, db_name, tmp_path, container):
	if not os.path.isfile(tmp_file := os.path.join(tmp_path,"results_tab.tsv")):
		run_command(f"python -m virulencefinder.__main__ -ifa {assembly} -o {tmp_path} -x -q -d {db_name}",container=container,singularity_cmd="exec")
	if not os.path.isfile(tmp_file):
		with open(tmp_file,"w") as g:
			g.write("Database	Virulence factor	Identity	Query / Template length	Contig	Position in contig	Protein function	Accession number\n")

		

def parse_result(rawfile, outfile):
	if not os.path.isfile(rawfile):
		return
	df = pd.read_csv(rawfile,sep="\t")
	with open(outfile, "w") as g:
		g.write(",".join(sorted(map(str,df["Virulence factor"].unique()))))
		g.write("\n")
	msg(f"Ready with {outfile}")

def read_output(outfile):
	return {"virulencefinder": get_file_content(outfile)}

def main(args=None):
	pargs = parse_args(args)
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/virulencefinder/{genome}.virulencefinder.tsv"
	tempdir = pargs.tmp if pargs.tmp else f"temp/virulencefinder/{genome}_virulencefinder"
	rawfile = os.path.join(tempdir, "results_tab.tsv")
	
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping busco")
		return
	
	create_paths(tempdir, Path(outfile).parent)
	
	if not os.path.isfile(rawfile):
		run_analysis(pargs.assembly, pargs.db_name, tempdir, pargs.container)
	parse_result(rawfile, outfile)

if __name__ == "__main__":
	main()
