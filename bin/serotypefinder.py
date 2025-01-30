from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/serotypefinder/<genome>.serotypefinder.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/serotypefinder")
	parser.add_argument("-db_path", help="Serotypefinder download path",default = "databases")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/serotypefinder_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def install_database(db_path,db_name="",container=None):
	wd = Path.cwd()
	path = Path(db_path).absolute()
	if path.endswith("serotypefinder_db"):
		path = path.parent
	try:
		mkdir_force(path)
		if not os.path.isdir(path):
			os.chdir(path)
			run_command("git clone https://bitbucket.org/genomicepidemiology/serotypefinder_db.git")
		os.chdir(Path(path/"serotypefinder_db"))
		if not all(os.path.isfile(f) for f in [f"{pre}.{suf}" for pre in ["H_type", "O_type"] for suf in ["comp.b","length.b","name","seq.b"]]):
			run_command(f"python3 ./INSTALL.py")
	except:
		pass
	finally:
		os.chdir(wd)


def run_analysis(genome, assembly, db_path, res_path, tmp_path,container):
	if not os.path.isfile(Path(res_path/"results_tab.tsv")):
		run_command(f"serotypefinder -i {assembly} -p {db_path} -x -o {res_path} -tmp {tmp_path} -q", container=container)

def parse_result(rawfile, outfile):
	df = pd.read_csv(rawfile,sep="\t")
	types = {"H": set(), "O": set()}
	for item in df["Serotype"].dropna().tolist():
		if len(item):
			if (x := item[0]) in types:
				types[x].add(item)
	with open(outfile, "w") as g:
		wtr = csv.writer(g, delimiter="\t")
		wtr.writerow(["H-type", "O-type"])
		wtr.writerow(["|".join(types["H"]), "|".join(types["O"])])


def read_output(outfile):
	return read_oneliner_table(outfile)

def check_install():
	return check_install_general("serotypefinder", "-h", container=pargs.container)

def main(args=None):
	global pargs
	pargs = parse_args(args)
	if not check_install():
		return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/serotypefinder/{genome}.serotypefinder.tsv"

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping serotypefinder")
		return
	
	create_paths(pargs.tmp, Path(outfile).parent, pargs.db_path)
	
	run_analysis(genome, pargs.assembly, outfile, pargs.container)

if __name__ == "__main__":
	main()
