from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path

module_name = "genomad"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/genomad/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir, default: temp/genomad/<genome>_genomad")
	parser.add_argument("-db_path", help="Genomad database", default="/node8_R10/kintses_lab/databases/genomad/genomad_v1.7")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/genomad_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(sample, assembly, outdir, db, threads, container):
	"""Runs Genomad end-to-end analysis."""
	result = run_command(f"end-to-end --conservative --splits 8 --cleanup --quiet -t {threads} {assembly} {outdir} {db}", container=container, singularity_cmd='run', bind="")

def process_genomad_result(plasmid_file, virus_file, outfile):
	"""Processes Genomad results to extract plasmid and viral lengths along with AMR genes."""
	
	if not os.path.isfile(plasmid_file) or not os.path.isfile(virus_file):
		msg(f"Error: One or more Genomad result files are missing.", log_level=logging.ERROR)
		return
		
	pl_length, vir_length = 0, 0
	amr_genes = set()
	
	try:
		with open(plasmid_file) as f:
			rdr = csv.reader(f, delimiter='\t')
			next(rdr, None) #Skip header
			for row in rdr:
				pl_length += int(row[1])
				amr_genes.update(row[9].split(";"))
		
		with open(virus_file) as f:
			rdr = csv.reader(f, delimiter='\t')
			next(rdr, None)
			for row in rdr:
				vir_length += int(row[1])
		
		amr_genes.discard("NA")
		all_amr_genes = "|".join(sorted(amr_genes)) if amr_genes else "-"
		
		with open(outfile,"w") as g:
			wtr = csv.writer(g,delimiter="\t")
			wtr.writerow([f"Genomad|{item}" for item in ["Plasmid_length","AMR_gene_number","AMR_gene_list","Viral_length"]])
			wtr.writerow([pl_length,len(amr_genes),all_amr_genes, vir_length])
		msg(f"Genomad processing complete: {outfile}", log_level=logging.INFO)

	except Exception as e:
		msg(f"Error processing Genomad results: {e}", log_level=logging.ERROR)
		
def read_output(outfile):
	"""Reads Genomad output and returns extracted data."""
	if not os.path.isfile(outfile):
		msg(f"Warning: Output file {outfile} not found.", log_level=logging.WARNING)
		return {"genomad": "NA"}
	return read_oneliner_table(outfile)

def check_install(container):
	"""Checks if Genomad is installed inside the container."""
	return check_install_general("", "--version", container=container, singularity_cmd='run')

def main(args=None):
	"""Main function to execute Genomad analysis."""
	pargs = parse_args(args)
	#if not check_install(pargs.container):
	#	msg("Error: Genomad is not installed or not working.", log_level=logging.ERROR)
	#	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	
	# File paths
	outfile = pargs.output if pargs.output else os.path.join("types","genomad",f"{genome}.genomad.tsv")
	tempdir = pargs.tmp if pargs.tmp else os.path.join("temp","genomad",f"{genome}_genomad")
	
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	create_paths(tempdir, Path(outfile).parent)
	
	plasmid_file = os.path.join(tempdir, f"{genome}_summary", f"{genome}_plasmid_summary.tsv")
	virus_file = os.path.join(tempdir, f"{genome}_summary", f"{genome}_virus_summary.tsv")
	
	if not all (os.path.isfile(x) for x in [plasmid_file, virus_file]):
		run_analysis(genome, pargs.assembly, tempdir, pargs.db_path, pargs.threads, pargs.container)
	
	process_genomad_result(plasmid_file, virus_file, outfile)


if __name__ == "__main__":
	main()
