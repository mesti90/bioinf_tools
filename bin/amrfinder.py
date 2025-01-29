from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be only fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/mlst/<genome>.mlst.<db>.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default=temp/amrfinder")
	parser.add_argument("-db_name", help="Amrfinder database (Escherichia etc.)", required=True)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/amr_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)


def run_analysis(assembly, tmpdir, db_name, threads, amr_raw, container):
	run_command(f"amrfinder -n {assembly} -O {db_name} --threads {threads} -q -o {amr_raw}", pargs.container)

def parse_result(amr_raw, outfile): #TODO
	df = pd.read_csv(amr_raw, sep="\t")
	df["Element_symbol"] = None
	

def read_output(outfile):
	#TODO
	return {f"amrfinder": None}

def check_install():
	return check_install_general("amrfinder", "-h", container=pargs.container)


def main(args=None):
	global pargs
	pargs = parse_args(args)
	if not check_install():
		return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/amrfinder/{genome}.amrfinder.tsv"
	tmpdir = pargs.tmp if pargs.tmp else f"temp/amrfinder"
	
	mlst_tmp_out_tab = str(Path(tmpdir/"results_tab.tsv"))
	mlst_tmp_out_txt = str(Path(tmpdir/"results_txt.tsv"))

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping mlst")
		return
	
	create_paths(tmpdir, Path(outfile).parent)
	
	if not all (os.path.isfile(path) for path in [mlst_tmp_out_tab, mlst_tmp_out_txt]):
		run_analysis(pargs.assembly, tmpdir, pargs.db_path, pargs.db_name, pargs.container)

if __name__ == "__main__":
	main()
