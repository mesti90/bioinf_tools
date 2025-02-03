#!/usr/bin/python3

from basic_functions import *

def parse_args(args=None):
	"""
	Parses command-line arguments.
	"""
	parser = argparse.ArgumentParser(description="Download and process CARD/ResFinder databases.")
	parser.add_argument("-db_path", help="Path to store downloaded databases",default="/node8_R10/kintses_lab/databases/cardres")
	parser.add_argument("-container", help="Singularity containers", default={"emboss":"/node10_R10/vasarhelyib/docker/emboss_6.6.0.sif","diamond":"/node10_R10/vasarhelyib/docker/diamond_version2.1.11.sif"})
	args = filter_args(parser, args)
	return parser.parse_args()
	
def download_card(db_path):
	"""
	Downloads and extracts the CARD database.
	"""
	card_dir = os.path.join(db_path, "card_db")
	mkdir_force(card_dir)
	bz_file = os.path.join(db_path, "card.tar.bz2")
	run_command(f"wget -q https://card.mcmaster.ca/latest/data -O {bz_file}")
	run_command(f"tar -xf {bz_file} -C {card_dir}")
	os.remove(bz_file)

def download_resfinder(db_path, container):
	"""Downloads the ResFinder database and translates sequences using `transeq`."""
	resfinder_dir = os.path.join(db_path, "resfinder_db")
	mkdir_force(resfinder_dir)
	run_command(f"git clone -q https://git@bitbucket.org/genomicepidemiology/resfinder_db.git {resfinder_dir}")
	input_fasta = os.path.join(resfinder_dir, "all.fsa")
	output_fasta = os.path.join(resfinder_dir, "all.faa")
	
	run_command(f"transeq -methionine -trim {input_fasta} {output_fasta}", container=container)
	
	if not os.path.isfile(output_fasta):
		raise RuntimeError(f"Error: `transeq` failed, output file not found: {output_fasta}")

	msg(f"ResFinder database downloaded and translated successfully in {resfinder_dir}", log_level=logging.INFO)


def read_db_table(file_path,index_col,prefix):
	"""Reads a database table into a dictionary and prepares prefixed column headers."""
	if not os.path.exists(file_path):
		raise FileNotFoundError(f"File not found: {file_path}")
	
	df = pd.read_csv(file_path, dtype=str, sep="\t").fillna("")
	df.set_index(index_col, inplace=True)
	df.columns = [f"{prefix}|{item}" for item in df.columns]
	df = df.groupby(level=0).first()
	return df.to_dict("index"),list(df.columns)


def parse_fasta_files(res_info, card_info, res_headers, card_headers, db_path, output_path):
	"""Parses FASTA files from CARD and ResFinder databases, generating combined outputs."""
	card_faa_files = glob.glob(os.path.join(db_path, "card_db", "protein_fasta*.fasta"))
	resfinder_faa = os.path.join(db_path, "resfinder_db","all.faa")
	if not os.path.exists(resfinder_faa) or not card_faa_files:
		raise FileNotFoundError("FASTA files from ResFinder or CARD are missing.")
	
	seq_index = {}
	info_dict = defaultdict(lambda: {header: "" for header in res_headers + card_headers})
	sequences = []
	total_index = 0
	
	for is_card, fasta_file in enumerate([resfinder_faa] + card_faa_files):
		info_source = card_info if is_card else res_info
		for record in SeqIO.parse(fasta_file, "fasta"):
			if (seq := str(record.seq)) not in seq_index:
				total_index += 1
				seq_index[seq] = total_index
				sequences.append(seq)
			current_index = seq_index[seq]
			
			record_id = record.id.split("|")[2] if is_card else record.id.rsplit("_", 1)[0]
			if record_id in info_source:
				for key, value in info_source[record_id].items():
					info_dict[current_index][key] = value

	write_combined_outputs(sequences, info_dict, res_headers, card_headers, output_path)

def write_combined_outputs(sequences, info_dict, res_headers, card_headers, output_path):
	"""
	Writes the combined FASTA file and information table.
	"""
	mkdir_force(output_path)
	output_fasta = os.path.join(output_path, "cardres.faa")
	output_info = os.path.join(output_path, "cardres_info.tsv")
	padding = len(str(len(sequences)))

	with open(output_fasta, "w") as fasta_file, open(output_info, "w") as info_file:
		info_writer = csv.writer(info_file, delimiter="\t")
		info_writer.writerow(["ID"] + card_headers + res_headers)

		for idx, seq in enumerate(sequences, start=1):
			cardres_id = f"CardRes_{idx:0{padding}}"
			fasta_file.write(f">{cardres_id}\n{seq}\n")
			info_writer.writerow([cardres_id] + [info_dict[idx].get(header, "") for header in card_headers + res_headers])

def create_diamond_database(output_dir, container):
	"""Creates a DIAMOND database from cardres.faa"""
	infile = os.path.join(output_dir, "cardres.faa")
	outfile = os.path.join(output_dir, "cardres.dmnd")

	if not os.path.isfile(infile):
		raise FileNotFoundError(f"Error: Input FASTA file not found: {infile}")
	run_command(f"diamond makedb --in {infile} --db {outfile}", container=container)
	
	if not os.path.isfile(outfile):
		raise RuntimeError(f"Error: DIAMOND database creation failed: {outfile}")

	msg(f"DIAMOND database created successfully: {outfile}", log_level=logging.INFO)


def main(args=None, db_path=None, container=None):
	try:
		pargs = parse_args(args)
		if db_path:
			pargs.db_path = db_path
		if container:
			pargs.container = container
		mkdir_force(pargs.db_path)
		download_card(pargs.db_path)
		download_resfinder(pargs.db_path, pargs.container["emboss"])
		res_data, res_headers = read_db_table(os.path.join(pargs.db_path, "resfinder_db", "phenotypes.txt"), "Gene_accession no.", "RES")
		card_data, card_headers = read_db_table(os.path.join(pargs.db_path, "card_db","aro_index.tsv"), "ARO Accession", "CARD")
		parse_fasta_files(res_data, card_data, res_headers, card_headers, pargs.db_path, pargs.db_path)
		create_diamond_database(pargs.db_path, pargs.container["diamond"])
		
	except Exception as e:
		print(f"Error: {e}")
	


if __name__ == "__main__":
	main()
