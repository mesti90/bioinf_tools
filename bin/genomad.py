from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-a", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-g", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-o", help="Output file",default="types/genomad/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/genomad/<genome>_genomad")
	parser.add_argument("-db", help="Genomad database", default="/node8_R10/kintses_lab/databases/genomad/genomad_v1.7")
	parser.add_argument("-n", help="Number of threads", type=int, default=1)
	return parser.parse_args(args)

def check_install():
	try:
		result = subprocess.run(["genomad", "--version"], capture_output=True, text=True, check=True)
		return True
	except FileNotFoundError:
		print("Genomad is not installed. Please install this software.")
		return False
	except subprocess.CalledProcessError as e:
		print(f"Error checking genomad installation: {e}")
		return False

def run_analysis(sample, assembly, outdir, db, threads=1):
	sysexec(f"genomad end-to-end --conservative --splits 8 --cleanup --quiet -t {threads} {assembly} {outdir} {db}")
	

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


def main(args=None):
	if not check_install():
		return
	pargs = parse_args(args)
	genome = pargs.g if pargs.g else get_basename(pargs.a)
	
	# File paths
	outfile = pargs.o if pargs.o else f"types/genomad/{genome}.genomad.tsv")
	tempdir = pargs.tmp if pargs.tmp else f"temp/genomad/{genome}_genomad"
	
	
	for path in [tempdir, Path(outfile).parent]:
		mkdir_force(path)
	
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping genomad")
		return
	
	plasmid_file = Path(tempdir/f"{sample}_summary/{sample}_plasmid_summary.tsv")
	virus_file = Path(tempdir/f"{sample}_summary/{sample}_virus_summary.tsv")
	
	if not all ([os.path.isfile(x) for x in [plasmid_file, virus_file]]):
		run_analysis(genome, pargs.a, tempdir, db, threads=1):
	
	process_genomad_result(plasmid_file, virus_file, outfile)


if __name__ == "__main__":
	main()
