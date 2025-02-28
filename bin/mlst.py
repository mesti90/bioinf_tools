from basic_functions import *

import os
import shutil
import argparse
from pathlib import Path

module_name = "mlst"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be only fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/mlst/<genome>.mlst.<db>.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default=temp/mlst.<db>")
	parser.add_argument("-db_path", help="Database path",default = "/node8_R10/kintses_lab/databases/mlst/mlst_db/")
	parser.add_argument("-db_name", help="Database (e.g. ecoli or ecoli_2)", required=True)
	parser.add_argument("-container", help="Singularity container for executing script")
	args = filter_args(parser, args)
	return parser.parse_args(args)


def install_database(db_path=None,db_name="",container=None):
	path = Path(db_path).absolute()
	if str(path).endswith("mlst_db"):
		path = path.parent
	path_of_db = Path(path/"mlst_db")
	try:
	#if True:
		mkdir_force(path)
		if not os.path.isdir(path_of_db):
			run_command(f"git clone https://bitbucket.org/genomicepidemiology/mlst_db.git {path_of_db}")
		msg(f"MLST database installed here: {path_of_db}")
	except Exception as e:
		msg(f"MLST database error: {e}")
	

def run_analysis(assembly, tmpdir, db_path, db_name, container):
	run_command(f"mlst -i {assembly} -x -p {db_path} -o {tmpdir} -t {tmpdir} -s {db_name} -q", container = container)

def parse_raw_mlst(mlst_result_txt, output):
	with open(mlst_result_txt) as f:
		st = "NA"
		for line in f:
			line = line.strip()
			if line.startswith("Sequence Type"):
				if (st := line.split()[-1]) == "Unknown":
					st = "NA"
				break
			###elif line.startswith("Nearest"):
			###	st = f"Near:{line.split()[-1]}"
			###	break
	with open(output, "w") as g:
		g.write(st)

def read_output(outfile):
	key = outfile.split(".")[-2]
	return {key: get_file_content(outfile)}

def check_install(container):
	return check_install_general("mlst", "-h", container=container)

def main(args=None):
	global pargs
	pargs = parse_args(args)
	##if not check_install(pargs.container):
	##	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/mlst/{genome}.mlst.{pargs.db_name}.tsv"
	tmpdir = pargs.tmp if pargs.tmp else f"temp/mlst/{genome}.mlst.{pargs.db_name}"
	
	mlst_tmp_out_tab = os.path.join(tmpdir,"results_tab.tsv")
	mlst_tmp_out_txt = os.path.join(tmpdir,"results.txt")

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	create_paths(tmpdir, Path(outfile).parent)
	
	if not all ([os.path.isfile(path) for path in [mlst_tmp_out_tab, mlst_tmp_out_txt]]):
		run_analysis(pargs.assembly, tmpdir, pargs.db_path, pargs.db_name, pargs.container)
	
	parse_raw_mlst(mlst_tmp_out_txt, outfile)

if __name__ == "__main__":
	main()
