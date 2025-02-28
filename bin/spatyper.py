from basic_functions import *

import os
import shutil
import argparse
from pathlib import Path

module_name = "spatyper"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/spatyper/<genome>.spatyper.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default=temp/spatyper.<db>")
	parser.add_argument("-db_path", help="Database path",default = "/node8_R10/kintses_lab/databases/spatyper/spatyper_db_20250226")
	parser.add_argument("-container", help="Singularity container for executing script")
	args = filter_args(parser, args)
	return parser.parse_args(args)


def install_database(db_path=None,db_name="",container=None):
	path = Path(db_path).absolute()
	try:
		if not os.path.isdir(path_of_db):
			mkdir_force(path.parent)
			run_command(f"git clone https://bitbucket.org/genomicepidemiology/spatyper_db.git {path_of_db}", container = container)
		msg(f"SPAtyper database installed here: {path_of_db}")
	except Exception as e:
		msg(f"SPAtyper database error: {e}")
	

def run_analysis(assembly, tmpdir, db_path, container):
	db_path = os.path.abspath(db_path)
	assembly = os.path.abspath(assembly)
	tmpdir = os.path.abspath(tmpdir)
	if not db_path.endswith("/"):
		db_path = f"{db_path}/"
	cwd = os.getcwd()
	os.chdir(tmpdir)
	try:
		run_command(f"spatyper -i {assembly} -db {db_path} -o {tmpdir}", container = container)
	except:
		pass
	finally:
		os.chdir(cwd)
	

def parse_raw_spatyper(raw, outfile):
	df = pd.read_csv(raw, sep='\t', comment='#', header=None)
	spa_types = "|".join(sorted(set(df.iloc[:, 0].tolist())))
	with open(outfile, "w") as g:
		g.write(f"{spa_types}\n")

def read_output(outfile):
	key = outfile.split(".")[-2]
	content = get_file_content(outfile)
	if content in ['', 'unknown']:
		content = "NA"
	return {key: content}

def check_install(container):
	return check_install_general("spatyper", "-h", container=container)

def main(args=None):

	pargs = parse_args(args)
	##if not check_install(pargs.container):
	##	return
	if pargs.assembly.endswith(".gz"):
		msg(f"spatyper accepts only unzipped assemblies")
		return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else os.path.join("types","spatyper", f"{genome}.spatyper.tsv")
	tmpdir = pargs.tmp if pargs.tmp else os.path.join("temp","spatyper",f"{genome}_spatyper")
	
	raw_result = os.path.join(tmpdir, "spaType_results.tsv")
	
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	create_paths(tmpdir, Path(outfile).parent)
	
	if not os.path.isfile(raw_result):
		run_analysis(pargs.assembly, tmpdir, pargs.db_path, pargs.container)
	
	parse_raw_spatyper(raw_result, outfile)

if __name__ == "__main__":
	main()
