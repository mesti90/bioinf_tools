from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-a", help="Assembly file. Might be only fasta",required=True)
	parser.add_argument("-g", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-o", help="Output file, default: types/mlst/<genome>.mlst.<db>.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default=temp/mlst.<db>")
	parser.add_argument("-db_path", help="Database path",default = "/node8_R10/kintses_lab/databases/mlst/mlst_db/")
	parser.add_argument("-db", help="Database (e.g. ecoli or ecoli_2)", required=True)
	return parser.parse_args(args)


def run_analysis(assembly, tmpdir, db_path, db_name):
	sysexec(f"mlst -i {assembly} -x -p {db_path} -o {tmpdir} -t {tmpdir} -s {db_name} -q")
	shutil.copy(f"{tmpdir}/results_tab.tsv","../{2}/{0}_mlst_{1}_results_tab.tsv".format(genome,db,config['genomannot']['folder']))
		shutil.copy("{0}_mlst_{1}_results/results.txt".format(genome,db),"../{2}/{0}_mlst_{1}_results.txt".format(genome,db,config['genomannot']['folder']))

def mlst_prevalence(genomes): #TODO
	msg("Creating prevalence file for MLST")
	path = MLST_DIR+"/mlst_results"
	dflist = []
	mlst_types = defaultdict(lambda:defaultdict(lambda: "N/A"))
	tags = ['ecoli','ecoli_2']
	for genome in genomes:
		for tag in tags:
			df = pd.read_csv("{}/{}_mlst_{}_results_tab.tsv".format(path,genome,tag),sep="\t")
			df.insert(0,"MLST_DB",tag)
			df.insert(0,'Genome',genome)
			dflist.append(df)
			with open("{}/{}_mlst_{}_results.txt".format(path,genome,tag), "r") as f:
				for line in f:
					line = line.strip()
					if line.startswith("Sequence Type"):
						st = line.split()[-1]
						if st != "Unknown":
							break
					elif line.startswith("Nearest"):
						st = line.split()[-1]
				mlst_types[genome][tag] = st
	concatdf = pd.concat(dflist)
	concatdf.to_csv(PREFIX + "_mlst_details_tab.tsv",sep="\t",index=False)
	genome_gene_type = defaultdict(lambda:defaultdict(set))
	mlst_outrows = [ [genome] + [mlst_types[genome][tag] for tag in tags] for genome in genomes ]
	rows_to_csv(mlst_outrows,"{}_genome_mlst.tsv".format(PREFIX),header=["Genome"] + tags)



def main(args=None):
	if not check_install("mlst", "mlst -h"):
		return
	pargs = parse_args(args)
	genome = pargs.g if pargs.g else get_basename(pargs.a)
	outfile = pargs.o if pargs.o else f"types/mlst/{genome}.mlst.{pargs.db}.tsv"
	tmpdir = pargs.tmp if pargs.tmp else f"temp/mlst.{pargs.db}"

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping mlst")
		return
	
	create_paths(tmpdir, Path(outfile).parent)
	
	run_analysis(pargs.a, pargs.db_path, tmpdir, pargs.db, outfile)

if __name__ == "__main__":
	main()
