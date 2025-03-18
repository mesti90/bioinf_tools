from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path
import importlib

module_name = "diamond_blastp"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/<db_name_base>/<genome>.<db_name_base>.tsv")
	parser.add_argument("-db_path", help="CardRes database path",default ="/node8_R10/kintses_lab/databases/cardres/v250203")
	parser.add_argument("-db_name", help="CardRes database name",default = "cardres.dmnd")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default={"diamond":"/node10_R10/vasarhelyib/docker/diamond_version2.1.11.sif","emboss":"/node10_R10/vasarhelyib/docker/emboss_6.6.0.sif"})
	args = filter_args(parser, args)
	return parser.parse_args(args)

def install_database(db_path=None,db_name=None,container=None,**kwargs):
	"""Installs the CardRes database (Not fully implemented)."""
	if os.path.isdir(db_path) and os.listdir(db_path):
		msg(f"CardRes database already installed here: {db_path}")
		return
	try:
		diamond_container = container.get("diamond", None) if isinstance(container, dict) else None
		emboss_container = container.get("emboss", None) if isinstance(container, dict) else None
		build_cardres_db = importlib.import_module("build_cardres_db")
		build_cardres_db.main(db_path=db_path, container={"diamond": diamond_container, "emboss": emboss_container})
	except Exception as e:
		msg(f"Error installing database: {e}", log_level=logging.ERROR)
		
def run_analysis(genome, assembly, db_path, db_name, outfile, threads, container):
	"""Runs DIAMOND blastp analysis using the CardRes database."""
	if os.path.isfile(outfile):
		msg(f"Output already exists: {outfile}. Skipping analysis.", log_level=logging.INFO)
		return
	
	db = os.path.join(db_path, db_name)
	cmd = f"diamond blastp -c1 --query {assembly} --db {db} --out {outfile} --sensitive --header --outfmt 6 qseqid sseqid length qlen slen qstart qend sstart send pident evalue bitscore qcovhsp scovhsp --query-cover 80 --query-gencode 11 --min-orf 1 --id 80 --threads {threads} --quiet --max-target-seqs 1"
	result = run_command(cmd, container)
	
	#if result.stderr or "Error" in result.stdout:
	#	msg(f"DIAMOND blastp execution failed: {result.stderr or result.stdout}", log_level=logging.ERROR)
	#	raise RuntimeError("DIAMOND blastp execution failed.")

def parse_raw(raw_out, outfile):
	with open(raw_out, "r") as f:
		lines = f.readlines()
	
	# Find the line that starts with "# Fields"
	for line in lines:
		if line.startswith("# Fields"):
			# Extract column names dynamically
			column_names = line.strip().split(":")[1].strip().split(", ")
			break
	else:
		raise ValueError("No '# Fields' line found in the file.")

	# Read the tab-separated data, skipping all comment lines
	df = pd.read_csv(raw_out, comment="#", sep="\t", header=None, names=column_names)

	# Extract the "Subject ID" column (assumes it exists)
	if "Subject ID" not in df.columns:
		raise ValueError("Column 'Subject ID' not found in the file.")

	# Write the Subject IDs to the output file, joined by "|"
	with open(outfile, "w") as g:
		g.write(";".join(sorted(map(str, df["Subject ID"].unique()))))
	
	msg(f"Ready with {outfile}")


def read_output(outfile, dbname):
	"""Reads the DIAMOND blastp output."""
	if not os.path.isfile(outfile):
		msg(f"Warning: Output file {outfile} not found.", log_level=logging.WARNING)
		return {}
	return {dbname:get_file_content(outfile)}

def check_install(container):
	"""Checks if DIAMOND is installed inside the container."""
	return check_install_general("diamond", "help", container=container)

def main(args=None):
	"""Main function to execute CardResBlast analysis."""
	pargs = parse_args(args)
	#if not check_install(pargs.container):
	#	msg("Error: DIAMOND is not installed or not working.", log_level=logging.ERROR)
	#	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	db_name = Path(pargs.db_name).stem
	raw_out = f"temp/{db_name}/{genome}.{db_name}.tsv"
	outfile = pargs.output if pargs.output else f"types/{db_name}/{genome}.{db_name}.tsv"
	
	pargs.container = ast.literal_eval(pargs.container) if isinstance(pargs.container, str) else pargs.container
	
	container_diamond = pargs.container.get("diamond", None) if isinstance (pargs.container, dict) else None
	
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	create_paths(Path(outfile).parent, pargs.db_path, Path(raw_out).parent)
	if not os.path.isfile(raw_out):
		run_analysis(genome, pargs.assembly, pargs.db_path, pargs.db_name, raw_out, pargs.threads, container_diamond)
		
	parse_raw(raw_out, outfile)


if __name__ == "__main__":
	main()
