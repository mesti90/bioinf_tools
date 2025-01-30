from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file. Default=result/defensefinder/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/defensefinder/")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/defensefinder_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)



def run_analysis(assembly, outfolder, threads, container):
	silent = run_command(f"defense-finder run -o {outfolder} -w {threads} {assembly}", container=container)


def process_defensefinder_raw(raw, outfile):
	types, subtypes = set(), set()
	#Read defense finder result to extract types and subtypes
	with open(raw) as f:
		rdr = csv.reader(f,delimiter="\t")
		next(rdr) #Skip the header
		for row in rdr:
			types.add(row[1])
			subtypes.add(f"{row[1]}__{row[2]}")
	
	with open(outfile,"w", newline="") as g:
		wtr = csv.writer(g,delimiter="\t")
		wtr.writerow([f"Defensefinder|{x}" for x in ["Number_of_types","Types","Number_of_subtypes","Subtypes"]])
		all_types = "|".join(sorted(types)) if len(types) else "-"
		all_subtypes = "|".join(sorted(subtypes))  if len(subtypes) else "-"
		wtr.writerow([len(types), all_types, len(subtypes), all_subtypes])
	msg(f"Ready with {outfile}")

def read_output(outfile):
	return read_oneliner_table(outfile)

def check_install():
	return check_install_general("defense-finder", "version", pargs.container)

def main(args=None):
	global pargs
	pargs = parse_args(args)
	if not check_install():
		return
	assembly_base = get_basename(pargs.assembly)
	assembly_without_gz = remove_gz(os.path.basename(pargs.assembly))
	genome = pargs.genome if pargs.genome else assembly_base
	outfile = pargs.output if pargs.output else f"results/defensefinder/{genome}.defensefinder.tsv"
	df_raw = os.path.join(pargs.tmp,f"{assembly_without_gz}_defense_finder_systems.tsv")
	
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping defensefinder")
		return
	
	# Ensure required directories exist
	create_paths(pargs.tmp, Path(outfile).parent)
	
	if not os.path.isfile(df_raw):
		run_analysis(pargs.assembly, pargs.tmp, pargs.threads, pargs.container)

	process_defensefinder_raw(df_raw, outfile)



if __name__ == "__main__":
	main()
