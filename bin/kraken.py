from basic_functions import *

def parse_args():
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-a", help="Assembly file",required=True)
	parser.add_argument("-g", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-o", help="Output dir",default="result/kraken")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/kraken")
	parser.add_argument("-db", help="Kraken database", default="/node8_R10/kintses_lab/databases/kraken2/bacteria_v230502/")
	parser.add_argument("-n", help="Number of threads", type=int, default=1)
	return parser.parse_args()

def is_kraken2_installed():
	try:
		result = subprocess.run(["kraken2", "--version"], capture_output=True, text=True, check=True)
		return True
	except FileNotFoundError:
		print("Kraken2 is not installed. Please install this software.")
		return False
	except subprocess.CalledProcessError as e:
		print(f"Error checking Kraken2 installation: {e}")
		return False



def run_kraken(assembly,raw,report,db,threads=1):
	"""Run kraken2 classification"""
	sysexec(f"kraken2 --db {db} --threads {threads} --output {raw} --report {report} {assembly} > /dev/null 2> /dev/null")

def process_kraken_report(genome, kraken_report, kraken_out):
	"""Process Kraken2 report extracting the most frequent taxon."""
	msg(f"Processing {kraken_report}")
	fieldnames = ["assembly", "kraken2_taxid", "kraken2_taxon_name", "kraken2_taxid_freq"]
	outrow = {x:"NA" for x in fieldnames}
	outrow["assembly"] = genome
	frequency = 0
	with open(kraken_report) as f, open(kraken_out,"w") as g:
		wtr = csv.DictWriter(g,delimiter="\t", fieldnames=fieldnames)
		wtr.writeheader()
		
		#Iterate through the report lines
		for line in f:
			block = line.strip().split("\t")
			if block[3] == "S":
				_freq = smartfloat(block[0].strip())
				# Update outrow if frequency is greater
				if _freq > frequency:
					outrow.update({"kraken2_taxid": block[4].strip(),
						 "kraken2_taxon_name": block[5].strip(),
						 "kraken2_taxid_freq": block[0].strip()
						})
					frequency = _freq
				elif _freq == frequency:
					for ix, key in enumerate(fieldnames[1:], start = 4):
						outrow[key] = f"{outrow[key]}|{block[ix].strip()}"
		wtr.writerow(outrow)
	msg(f"Ready with {kraken_out}")

def main():
	if not is_kraken2_installed():
		return
	pargs = parse_args()
	genome = pargs.g if pargs.g else get_basename(pargs.a)
	
	# Ensure required directories exist
	for path in [pargs.tmp, pargs.o]:
		mkdir_force(path)

	# File paths
	kraken_base = os.path.join(pargs.tmp, genome)
	kraken_raw = f"{kraken_base}.kraken.raw.tsv"
	kraken_report = f"{kraken_base}.kraken.report.tsv"
	kraken_out = os.path.join(pargs.o, f"{genome}.kraken.tsv")

	# Skip processing if output already exists"""
	if os.path.isfile(kraken_out):
		msg(f"{kraken_out} exists, skipping kraken")
		return
	
	# Run kraken2 if the report file doesn't exist
	if not os.path.isfile(kraken_report):
		run_kraken(pargs.a, kraken_raw, kraken_report, pargs.db, pargs.n)

	# Process kraken2 report
	process_kraken_report(pargs.g, kraken_report, kraken_out)



if __name__ == "__main__":
	main()
