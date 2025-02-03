from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path

module_name = "serotypefinder"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/serotypefinder/<genome>.serotypefinder.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default: temp/serotypefinder/<genome>_serotypefinder")
	parser.add_argument("-db_path", help="Serotypefinder download path",default = "databases")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/serotypefinder_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def install_database(db_path=None,db_name="",container=None):
	path = Path(db_path).absolute()
	wd = os.getcwd()
	if str(path).endswith("serotypefinder_db"):
		path = path.parent
	path_of_db = Path(path/"serotypefinder_db")
	try:
	#if True:
		mkdir_force(path)
		if not os.path.isdir(path_of_db):
			run_command(f"git clone https://bitbucket.org/genomicepidemiology/serotypefinder_db.git {path_of_db}")
		if not all(os.path.isfile(f) for f in [os.path.join(path_of_db,f"{pre}.{suf}") for pre in ["H_type", "O_type"] for suf in ["comp.b","length.b","name","seq.b"]]):
			os.chdir(path_of_db)
			run_command("python3 ./INSTALL.py", container)
		msg(f"Serotypefinder database installed here: {path_of_db}")
	except Exception as e:
		msg(f"Serotypefinder database error: {e}")
	finally:
		os.chdir(wd)
	

def run_analysis(genome, assembly, db_path, res_path, tmp_path, raw_out, container):
	if not os.path.isfile(raw_out):
		run_command(f"serotypefinder.py -i {assembly} -p {db_path} -x -o {res_path} -tmp {tmp_path} -q", container=container, singularity_cmd="run")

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

def check_install(container):
	return check_install_general("serotypefinder.py", "-h", container=container, singularity_cmd="run")

def main(args=None):
	pargs = parse_args(args)
	#if not check_install(pargs.container):
	#	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/serotypefinder/{genome}.serotypefinder.tsv"	
	tempdir = pargs.tmp if pargs.tmp else f"temp/serotypefinder/{genome}_serotypefinder"
	raw_out = os.path.join(tempdir, "results_tab.tsv")
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return

	
	create_paths(tempdir, Path(outfile).parent, pargs.db_path)
	run_analysis(genome, pargs.assembly, pargs.db_path, tempdir, tempdir, raw_out, pargs.container)
	parse_result(raw_out, outfile)

if __name__ == "__main__":
	main()
