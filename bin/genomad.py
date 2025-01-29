from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file",default="types/genomad/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/genomad/<genome>_genomad")
	parser.add_argument("-db_path", help="Genomad database", default="/node8_R10/kintses_lab/databases/genomad/genomad_v1.7")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/genomad_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(sample, assembly, outdir, db, threads, container):
	run_command(f"genomad end-to-end --conservative --splits 8 --cleanup --quiet -t {threads} {assembly} {outdir} {db}", container=container)
	

def process_genomad_result(plasmid_file, virus_file, outfile):
	#Read plasmid file and collect lengths and AMR genes
	pl_length, vir_length = 0, 0
	amr_genes = set()
	with open(plasmid_file) as f:
		rdr = csv.reader(f, delimiter='\t')
		next(rdr) #Skip header
		for row in rdr:
			pl_length += int(row[1])
			amr_genes.update(row[9].split(";"))
	amr_genes.discard("NA")
	with open(virus_file) as f:
		rdr = csv.reader(f, delimiter='\t')
		next(rdr)
		for row in rdr:
			vir_length += int(row[1])
	msg(f"{sample}: printing to {outfile}")
	with open(outfile,"w") as g:
		wtr = csv.writer(g,delimiter="\t")
		wtr.writerow([f"Genomad|{item}" for item in ["Plasmid_length","AMR_gene_number","AMR_gene_list","Viral_length"]])
		all_amr_genes = "|".join(sorted(amr_genes)) if amr_genes else "-"
		wtr.writerow([pl_length,len(amr_genes),all_amr_genes, vir_length])

def read_output(outfile):
	return read_oneliner_table(outfile)

def check_install():
	return check_install_general("genomad", "--version", container=pargs.container)

def main(args=None):
	global pargs
	pargs = parse_args(args)
	if not check_install():
		return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	
	threads = 1
	
	# File paths
	outfile = pargs.output if pargs.output else f"types/genomad/{genome}.genomad.tsv"
	tempdir = pargs.tmp if pargs.tmp else f"temp/genomad/{genome}_genomad"
	
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping genomad")
		return
	
	create_paths(tempdir, Path(outfile).parent)
	
	plasmid_file = Path(tempdir/f"{sample}_summary/{sample}_plasmid_summary.tsv")
	virus_file = Path(tempdir/f"{sample}_summary/{sample}_virus_summary.tsv")
	
	if not all ([os.path.isfile(x) for x in [plasmid_file, virus_file]]):
		run_analysis(genome, pargs.assembly, tempdir, pargs.db_path, threads, pargs.container)
	
	process_genomad_result(plasmid_file, virus_file, outfile)


if __name__ == "__main__":
	main()
