#!/usr/bin/python3

#TODO: refactor modules using ChatGPT

from pathlib import Path
import sys
import importlib
import argparse
import multiprocessing as mp
import random
import os
import gc
from concurrent.futures import ProcessPoolExecutor
import country_converter as coco
import pandas as pd
import numpy as np
import re
import psutil
import logging
import pickle
from orderedset import OrderedSet
from Bio import Phylo
import matplotlib.pyplot as plt

CONTAINER_DIR = "/node8_R10/kintses_lab/containers"
DATABASE_DIR = "/node8_R10/kintses_lab/databases"
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

def init_logging(logdir,projectname):
	logging.basicConfig(format='%(asctime)s. %(levelname)s:%(message)s', filename=os.path.join(logdir,f"{Path(__file__).stem}_{projectname}_{time.strftime('%Y%m%d%H%M%S')}.log"), level=logging.INFO) #Ez ele nem kerulhet logging (msg/sysexec) parancs!!!
	logging.Formatter(fmt='%(asctime)s',datefmt="%Y")


def log_memory(tag=""):
	return
	"""Log memory usage to a separate log file."""
	process = psutil.Process(os.getpid())
	mem = process.memory_info().rss / (1024 * 1024)  # Convert to MB
	log_message = f"{tag} - Process {os.getpid()} using {mem:.2f} MB"

	print(log_message)  # Still print to console
	memory_logger.info(log_message)  # Log to memory_usage.log
	
gc.set_threshold(500, 5, 5)


def parse_args(args=None):
	"""Parse command-line arguments."""
	parser = argparse.ArgumentParser(
		formatter_class=argparse.ArgumentDefaultsHelpFormatter,
		description="Run genomic typing and analysis pipeline."
	)

	# --- General settings ---
	general = parser.add_argument_group("General settings")
	general.add_argument(
		"-s", "--samples",
		help="List of samples (TSV file).",
		default="samples.tsv"
	)
	general.add_argument(
		"--species",
		choices=["ecoli", "stapha", "cuti", "klebsi"],
		required=True,
		help="Specify the species: ecoli, stapha, cuti or klebsi."
	)
	general.add_argument(
		"-exclude_samples",
		help="List of samples to exclude."
	)
	general.add_argument(
		"-p", "--prefix",
		help="Prefix for output files.",
		default="samples"
	)
	general.add_argument(
		"-f", "--force",
		help="Force overwriting typing table.",
		action="store_true"
	)
	general.add_argument(
		"-debug",
		help="Enable debug mode.",
		action="store_true"
	)

	# --- Parallelization settings ---
	parallel = parser.add_argument_group("Parallelization settings")
	parallel.add_argument(
		"-n", "--threads",
		help="Number of threads (max 8 for Kraken to avoid memory overhead).",
		type=int,
		default=8
	)
	parallel.add_argument(
		"-threads_per_sample",
		help="Threads allowed per sample (threads_per_sample * threads ≤ 48).",
		type=int,
		default=4
	)

	# --- Tool selection ---
	tools = parser.add_argument_group("Tool selection")
	tools.add_argument(
		"-t", "--tools",
		help="Comma-separated list of tools to use.",
		type=lambda x: x.split(','),
		default=None
	)

	# --- Pipeline modules ---
	modules = parser.add_argument_group("Pipeline modules")
	modules.add_argument(
		"--typing",
		help="Run typing module only.",
		action="store_true"
	)
	modules.add_argument(
		"--collect",
		help="Run result collection only.",
		action="store_true"
	)
	modules.add_argument(
		"--tree",
		help="Run tree construction only.",
		action="store_true"
	)

	return parser.parse_args(args)


def setup_environment():
	"""Set up the environment by dynamically modifying sys.path and importing basic_functions globally."""
	if hasattr(sys, 'argv') and sys.argv[0]:  # Check if running interactively or as a script
		script_path = Path(sys.argv[0]).resolve()
	else:
		script_path = Path(".").resolve()  # Fallback to the current directory for interactive sessions
	tools_path = str((script_path.parent.parent / "bioinf_tools/bin").resolve())
	if tools_path not in sys.path:
		sys.path.append(tools_path)
	global basic_functions
	basic_functions = importlib.import_module("basic_functions")
	globals().update({name: getattr(basic_functions, name) for name in dir(basic_functions) if not name.startswith("_")})

def import_module(module_name):
	globals()[module_name] = importlib.import_module(module_name)



class Sample:
	def __init__(self, **kwargs):
		self.genome = None
		for key, value in kwargs.items():
			setattr(self, key, value)
		self.unzipped_assembly = f"temp/assembly/{self.genome}.fna"
		self.orf = f"proteins/{self.genome}.faa"
		self.orf_gz = f"proteins/{self.genome}.faa.gz"

class Tool:
	def __init__(self, **kwargs):
		for key, value in kwargs.items():
			setattr(self, key, value)
		self.ready = False
		self.check_container()
		type_dir = "types"
		if self.module_name is None:
			self.module_name = self.name
		self.set_module()
		if self.output is None:
			if self.genome:
				self.output = os.path.join(type_dir, self.name, f"{self.genome}.{self.name}.tsv")
			else:
				self.output = os.path.join(type_dir, self.name, f"*.{self.name}.tsv")
		if self.outtype is None:
			self.outtype = "tsv"
		if self.sort is None:
			self.sort = False
		if self.add_toolname is None:
			self.add_toolname = False
		self.allowed_species = kwargs.get("allowed_species", None)  # None means all species allowed
	
	def is_allowed_for(self, species):
		return self.allowed_species is None or species in self.allowed_species
		
	def check_container_sub(self,source, provider, version):
		container = os.path.join(self.container_dir, f"{provider}-{source}.{version}.sif")
		if not os.path.isfile(container):
			try:
				msg(f"Pulling {container}", onscreen=True)
				run_command(f"singularity pull -F {container} docker://{provider}/{source}:{version}")
			except Exception as e:
				msg("Error when trying to pull {container}", onscreen=True, log_level=logging.ERROR, color=Color.RED)
		return container
	
	def check_container(self):
		if self.docker_source and self.docker_provider and self.docker_version:
			if isinstance(self.docker_source, tuple):
				self.container = {}
				for s,p,v in zip(self.docker_source, self.docker_provider, self.docker_version):
					self.container[s] = self.check_container_sub(s,p,v)
			else:
				self.container = self.check_container_sub(self.docker_source, self.docker_provider, self.docker_version)
	
	def set_db_name(self, name):
		self.db_name = name
	
	def set_module(self):
		if self.module_name not in globals():
			try:
				import_module(self.module_name)
			except ImportError as e:
				msg(f"❌ Error importing module '{self.module_name}': {e}", color=Color.RED)
				self.module = None
				return
		self.module = globals().get(self.module_name, None)
	
	def __getattr__(self, name):
		"""Return None if an attribute is not found instead of raising an AttributeError."""
		return None


	def get_args(self):
		"""Convert the required and optional properties into command-line-style arguments.
		:return: A list of arguments."""
		args = []
		for key, value in vars(self).items():
			if value is not None:
				args.extend([f"-{key}", str(value)])

		return args

	def run(self,threads=1):
		"""Run the tool using its module and arguments."""
		if not self.ready:
			if debug:
				print(f"Running {self.name}")
			args = self.get_args()
			args.extend(["-threads", threads])
			self.module.main(args)
			self.ready = True
			msg(f"\033[92m{self.name} is ready\033[0m")
	
def read_sample_table(filepath, exclude_file=None, sep="\t"):
	msg(f"Reading samples from {filepath}", onscreen=True, color=Color.YELLOW)
	df = pd.read_csv(filepath, sep=sep, comment="#")
	# Normalize column names: lowercase and replace spaces with underscores
	df.columns = df.columns.str.lower().str.replace(" ", "_")
	if "genome" not in df.columns or "assembly" not in df.columns:
		msg(f"Error: {filepath} should contain a Genome and an Assembly column. Please edit accordingly.",color=Color.RED)
		return False
		
	if exclude_file and os.path.isfile(exclude_file):
		with open(exclude_file) as f:
			exclude_samples = set(line.strip().split()[0] for line in f if line.strip())
	else:
		exclude_samples = set()
	
	seen_samples = set()
	samples = []

		
	for row in df.to_dict(orient="records"):
		sample_name = row.get('genome')  # Adjust the key if the column name is different
		if sample_name and sample_name not in exclude_samples and sample_name not in seen_samples:
			samples.append(Sample(**row))
			seen_samples.add(sample_name)

	msg(f"Processing {len(samples)} samples",onscreen=True,color=Color.YELLOW)
	return samples


def get_enabled_tool_templates(tool_templates, species, db_overrides):
	enabled = {
		name: params for name, params in tool_templates.items()
		if params.get("allowed_species") is None or species in params["allowed_species"]
	}
	if species in db_overrides:
		for name, dbname in db_overrides[species].items():
			if name in enabled:
				enabled[name]["db_name"] = dbname
	return enabled

def set_tools(species=None, sample=None,threads=1, selected_tools=None):
	genome = getattr(sample, "genome", "")
	assembly = getattr(sample, "assembly", "")
	unzipped_assembly = getattr(sample, "unzipped_assembly", "")
	orf = getattr(sample, "orf", "")
	
	container_dir = CONTAINER_DIR
	db_dir = DATABASE_DIR
	
	tool_templates = {
		# Common tools (all species)
		"genomic_stats": dict(assembly=assembly, genome=genome, docker_provider="staphb", docker_source="seqtk", docker_version="1.4", allowed_species={"ecoli", "stapha", "cuti"}),
		"defensefinder": dict(assembly=unzipped_assembly, genome=genome, threads=threads, db_path=f"{db_dir}/defensefinder", docker_provider="mesti90", docker_source="defensefinder", docker_version="1.0", allowed_species={"ecoli", "stapha", "cuti","klebsi"}),
		"orf_predict": dict(assembly=unzipped_assembly, genome=genome, output=orf, docker_provider="staphb", docker_source="emboss", docker_version="6.6.0", outtype="-", allowed_species={"ecoli", "stapha", "cuti"}),
		"cardresblast": dict(module_name="diamond_blastp", orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), aa=True, db_path=f"{db_dir}/cardres/v250203", db_name="cardres.dmnd", threads=threads, outtype="str", allowed_species={"ecoli", "stapha", "cuti"}),
		"kraken": dict(assembly=unzipped_assembly, genome=genome, db_path=f"{db_dir}/kraken2", db_name="bacteria_v230502", threads=threads, docker_provider="staphb", docker_source="kraken2", docker_version="2.1.3", allowed_species={"ecoli", "stapha", "cuti"}),
		"genomad": dict(assembly=assembly, genome=genome, db_path=f"{db_dir}/genomad/genomad_v1.7", threads=threads, docker_provider="antoniopcamargo", docker_source="genomad", docker_version="1.8.1", allowed_species={"ecoli", "stapha", "cuti", "klebsi"}),

		# DB-dependent tools
		"busco": dict(assembly=unzipped_assembly, genome=genome, db_path=f"{db_dir}/busco", db_name="*", threads=threads, docker_provider="ezlabgva", docker_source="busco", docker_version="v5.8.2_cv1", outtype="str"),
		"mlst": dict(assembly=unzipped_assembly, genome=genome, db_path=f"{db_dir}/mlst/mlst_db", db_name="*", docker_provider="mesti90", docker_source="mlst", docker_version="1.0", outtype="str"),
		"amrfinder": dict(assembly=assembly, genome=genome, docker_provider="ncbi", docker_source="amr", docker_version="4.0.15-2024-12-18.1", db_name="*", threads=threads, sort=True, add_toolname=True, allowed_species={"ecoli", "stapha"}),
		"virulencefinder": dict(assembly=unzipped_assembly, genome=genome, db_name="*", docker_provider="mesti90", docker_source="virulencefinder", docker_version="1.0", outtype="str", allowed_species={"ecoli", "stapha"}),

		# Staph-specific
		"spatyper": dict(assembly=unzipped_assembly, genome=genome, db_path=f"{db_dir}/spatyper/spatyper_db_20250226", docker_provider="mesti90", docker_source="spatyper", docker_version="1.0", outtype="str", allowed_species={"stapha"}),
		"sccmec": dict(assembly=unzipped_assembly, genome=genome, docker_provider="mesti90", docker_source="sccmec", docker_version="1.0", allowed_species={"stapha"}),
		"cap": dict(orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), db_path=f"{db_dir}/S_aureus_genes/cap_genes", db_name="cap_genes.dmnd", threads=threads, allowed_species={"stapha"}),
		"tar": dict(orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), db_path=f"{db_dir}/S_aureus_genes/tar_genes", db_name="tar_genes.dmnd", threads=threads, allowed_species={"stapha"}),
		#"mrsa": dict(orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), db_path=f"{db_dir}/S_aureus_genes/mrsa_genes", db_name="mrsa_genes.dmnd", threads=threads, allowed_species={"stapha"}),

		# E. coli-specific
		"serotypefinder": dict(assembly=unzipped_assembly, genome=genome, db_path=f"{db_dir}/serotypefinder/serotypefinder_db", docker_provider="mesti90", docker_source="serotypefinder", docker_version="1.0", allowed_species={"ecoli"}),
		"papG": dict(module_name="diamond_blastp", orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), aa=True, db_path=f"{db_dir}/E_coli_genes/papG", db_name="papG.dmnd", threads=threads, outtype="str", allowed_species={"ecoli"}),
		"ectyper": dict(assembly=unzipped_assembly, genome=genome, docker_provider="hunyaa", docker_source="ectyper", docker_version="1.0", allowed_species={"ecoli"}),
		"clermontyping": dict(assembly=unzipped_assembly, genome=genome, docker_provider="mesti90", docker_source="clermontyping", docker_version="1.0", outtype="str", allowed_species={"ecoli"}),
		"clb": dict(module_name="diamond_blastp", orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), db_path=f"{db_dir}/E_coli_genes/colibactin", db_name="clb.dmnd", threads=threads, outtype="str", allowed_species={"ecoli"}),
		"fimH": dict(module_name="detect_protein_variants", orf=orf, genome=genome, db_path=f"{db_dir}/E_coli_genes/fimH", db_name="fimH.mature.dmnd", gene="fimH", gene_seq="fimH.mature.faa", variants="N70S,S78N,G73A,G73W,G73E,G73R,T158P,T158A,R166S,R166C,R166H", docker_provider=("buchfink", "staphb"), docker_source=("diamond", "mafft"), docker_version=("2.1.11", "7.526"), threads=threads, allowed_species={"ecoli"}),
		"membrane_proteins": dict(module_name="diamond_blastp", orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), db_path=f"{db_dir}/E_coli_genes/membrane_proteins", db_name="membrane_proteins.dmnd", threads=threads, outtype="str", allowed_species={"ecoli"}, add_aligned_seqs=1),
		"AIEC": dict(module_name="ecoli_aiec_typing", variant_file=f"types/fimH/{genome}.fimH.tsv", genome=genome, rules=['G73A', 'G73W', 'G73E', 'G73R', 'T158P', 'T158A', 'R166S', 'R166C', 'R166H'], allowed_species={"ecoli"}, outfile=f"types/aiec/{genome}.AIEC.tsv", outtype="str"),
		"ec_k_typer": dict(module_name="kaptive", assembly=unzipped_assembly, genome=genome, db_path=os.path.join(db_dir,"E_coli_genes","EC-K-typing","DB","EC-K-typing_group2and3_v1.3.gbk"), docker_provider="staphb", docker_source="kaptive", docker_version="3.0.0b6", allowed_species={"ecoli"}, outfile=f"types/ec_k_typer/{genome}.ec_k_typer.tsv", tmpdir="temp/ec_k_typer", outtype="str"),
		
		#Klebsiella pneumoniae specific
		#"capsulefinder": dict(module_name="capsulefinder", orf=orf, docker_provider="gempasteur", docker_source="macsyfinder", docker_version="2.1.6"
		"kleborate": dict(module_name="kleborate", assembly=unzipped_assembly, genome=genome,  docker_provider="staphb", docker_source="kleborate", docker_version="2.4.1",threads=threads, allowed_species={"klebsi"}, outtype="str"),
		#TODO: create module "kleborate" with command: f"kleborate -a {assembly} --all -o {klebo_out}"
		
		
		#Cutibacterium acnes specific
		"hyl": dict(module_name="diamond_blastp", orf=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), db_path=f"{db_dir}/Cutibacterium_acnes/genes/hyl", db_name="hyl.dmnd", threads=threads, outtype="str", allowed_species={"cuti"}),
		"barrnap": dict(module_name="barrnap", assembly=unzipped_assembly, genome=genome, docker_provider=("mesti90","staphb"), docker_source=("barrnap","seqkit"), docker_version=("1.0","2.10.0"), threads=threads, outtype="fna", tmp=f"temp/16S", output=f"types/16S/{genome}.16S_rRNA.fna", allowed_species={"cuti"}),
	}
	
	
	db_overrides = {
		"stapha": {
			"busco": "staphylococcus_odb12",
			"mlst": "saureus",
			"amrfinder": "Staphylococcus_aureus",
			"virulencefinder": "s.aureus_exoenzyme,s.aureus_hostimm,s.aureus_toxin",
		},
		"ecoli": {
			"busco": "enterobacteriaceae_odb12",
			"mlst": "ecoli",
			"amrfinder": "Escherichia",
			"virulencefinder": "virulence_ecoli,stx",
		},
		"cuti": {
			"busco": "propionibacteriaceae_odb12",
			"mlst": "cacnes",
		},
		"klebsi": {
			"busco": "enterobacteriaceae_odb12",
			"mlst": "klebsiella_pneumoniae",
		}
	}
	
	if species == "cuti":
		tool_templates["mlst"]["translate"] = f"{db_dir}/Cutibacterium_acnes/phylotypes/st_cc_phylo.tsv"
		tool_templates["mlst"]["outtype"] = "tsv"
		

	# filter tools for species
	enabled_tool_templates = get_enabled_tool_templates(tool_templates, species, db_overrides)
	
	all_tools = {
		name: Tool(name=name, container_dir=container_dir, **params)
		for name, params in enabled_tool_templates.items()
	}
	
	
	if hasattr(sample, "tools_to_run"):
		tool_names = sample.tools_to_run
	elif selected_tools:
		tool_names = selected_tools
	else:
		tool_names = list(all_tools)

	tools_to_return = {name: all_tools[name] for name in tool_names if name in all_tools}
	
	# ---- Inject orf_predict if needed ----
	if any(getattr(tool, "orf", False) for tool in tools_to_return.values()):
		if "orf_predict" not in tools_to_return:
			if not os.path.isfile(all_tools["orf_predict"].output):
				tools_to_return["orf_predict"] = all_tools["orf_predict"]

	return tools_to_return, all_tools

def install_databases(tools):
	msg("Checking databases", onscreen=True, color=Color.YELLOW)
	for key,tool in tools.items():
		module_name = tool.module_name
		import_module(module_name)
		required_args = ["db_path", "db_name","container"]  # List of attributes to check
		module = globals().get(module_name)
		if hasattr(module, "install_database"):
			kwargs = {arg: getattr(tool, arg) for arg in required_args if hasattr(tool, arg)}
			print(f"Checking/installing database for {module.__name__}")
			module.install_database(**kwargs)


def write_typing_results(results_dict, sample_dates_locations, outfile):
	"""Writes the final aggregated typing results."""
	
	meta_cols = []
	date_loc_dict = {}
	
	if sample_dates_locations:
		try:
			msg(f"Reading {sample_dates_locations}")
			df = pd.read_csv(sample_dates_locations, sep="\t", dtype=str).fillna("")
			meta_cols = [col for col in df.columns if col != "BioSample"] + ["UNRegion"]
			date_loc_dict = {row["BioSample"]: row.drop("BioSample").tolist() for _, row in df.iterrows()}
		except Exception as e:
			msg(f"Warning: Unable to read {sample_dates_locations} ({e}). Skipping metadata addition.")
			meta_cols = []
			date_loc_dict = {}
		
	# Collect all possible headers dynamically across all samples
	all_headers = OrderedDict({"Assembly": []})  # Ensure "Assembly" is always first
	for _, headers in results_dict.values():  # Extract header_entries from results
		for tool, columns in headers.items():
			if tool not in all_headers:
				all_headers[tool] = columns  # Keep tool-specific columns together

	# Generate final column order
	
	typing_cols = []
	for tool, columns in all_headers.items():
		typing_cols.extend(columns)  # Append tool-specific columns

	final_header = ["Assembly"] + meta_cols + typing_cols
	
	# Write results to file
	with open(outfile, "w", newline="") as g:
		writer = csv.DictWriter(g, delimiter="\t", fieldnames=final_header, extrasaction="ignore")
		writer.writeheader()

		for genome, (sample_data, _) in results_dict.items():
			# Replace any nan (from empty tool outputs) with "NA"
			for field in final_header:
				if field not in sample_data or sample_data[field] is None or str(sample_data[field]) == "nan":
					sample_data[field] = "NA"
			
			if meta_cols:
				date_loc_data = date_loc_dict.get(sample_data.get("BioSample", ""), ["NA"]*len(meta_cols))
				for col, val in zip(meta_cols, date_loc_data):
					sample_data[col] = val if val != "" else "NA"
				region = coco.convert(sample_data.get('country',''),to="UNRegion")
				if region == "not found":
					region = "NA"
				sample_data["UNRegion"] = region
						
			writer.writerow(sample_data)  # Write sample data row by row

	msg(f"Ready with {outfile}")
		


def wait_for_memory():
	while psutil.virtual_memory().percent > 80:  # Wait if RAM usage >80%
		log_memory("Waiting for memory to free up")
		time.sleep(2)  # Wait 2 seconds and recheck
	
def process_sample(sample, threads = 1, selected_tools=None,species=None, typedir="types"):
	tools, _ = set_tools(sample=sample,selected_tools=selected_tools, species=species)
	if not len(tools):
		return
	msg(f"{sample.genome}: running {len(tools)} tool(s): {','.join(tools.keys())}",onscreen=True,color=Color.CYAN)
	log_memory(f"Before processing {sample.genome}")
	
	gunzip_needed = False
	for tool in tools.values():
		if hasattr(tool, "assembly") and tool.assembly == sample.unzipped_assembly:
			gunzip_needed = True
	
	if not check_gz_integrity(sample.assembly):
		msg(f"{sample.genome}: ERROR. {sample.assembly} is corrupt", color=Color.RED)
		return
	
	if gunzip_needed:
		gunzip(sample.assembly, sample.unzipped_assembly)
	
	if "orf_predict" in tools and not os.path.isfile(tools['orf_predict'].output):
		tools['orf_predict'].run()
	
	tools_random_order = list(tools.items()).copy()
	random.shuffle(tools_random_order)
	
	
	
	for _,tool in tools_random_order:
		msg(f"{sample.genome}: starting {tool.module_name} with {threads} threads", color=Color.CYAN) 
		#?if tool.module_name == "kraken":
		#?	tool.run(threads=threads)
		#?else:
		tool.run(threads=threads)
		gc.collect()
		log_memory(f"After running {tool.module_name}")
		msg(f"{sample.genome}: ready with {tool.module_name}", color=Color.GREEN) 
	
	msg(f"{sample.genome}: ready", onscreen=True, color=Color.YELLOW)
	gc.collect()
	log_memory(f"After processing {sample.genome}")
	


def validate_tools(tools):
	problematic_modules = set()  # Store modules that failed to import
	wrong_modules = set()  # Store modules that failed the `check_install`
	modules_to_check = set()  # To avoid duplicate checks

	for _, tool in tools.items():
		#try:
			tool.check_container()
			module = import_module(tool.module_name)
			if hasattr(module, "check_install") and module not in modules_to_check:
				modules_to_check.add(module)
				if not module.check_install():
					wrong_modules.add(tool.module_name)
		#except Exception as e:
		#	problematic_modules.add(tool.module_name)
	
	
	# Report problematic modules
	if problematic_modules:
		print("The following modules were impossible to import:")
		for mod in problematic_modules:
			print(f"- {mod}")

	# Report modules with installation issues
	if wrong_modules:
		print("Unfortunately, the underlying software(s) for the following modules are not found:")
		for mod in wrong_modules:
			print(f"- {mod}")

	# Return results
	return not(len(problematic_modules) + len(wrong_modules))


def print_tools(tools):
	toolnames = ", ".join(tool.name for tool in tools.values())
	msg(f"The following tool(s) will be applied: {toolnames}", onscreen=True, color=Color.MAGENTA)

def worker(queue):
	log_memory("Worker started")
	while True:
		args = queue.get()
		if args is None:
			break  # Exit signal
		log_memory("Before processing")
		process_sample(*args)
		log_memory("After processing")

def process_all_samples(samples, pargs, typedir):
	total_samples = len(samples)
	if (concurrence := min(total_samples, pargs.threads)) * pargs.threads_per_sample  > 48:
		pargs.threads_per_sample = max(1, 48 // concurrence)
	
	random.shuffle(samples)
	
	msg(f"Processing {total_samples} sample(s) with {pargs.threads} thread(s), using {pargs.threads_per_sample} thread(s) per sample", onscreen=True, color=Color.YELLOW)
	
	run_args = [(sample, pargs.threads_per_sample, pargs.tools, pargs.species, typedir) for sample in samples]
	
	if debug or pargs.threads == 1:
		for arg in run_args:
			process_sample(*arg)
		
		return
		
	queue = mp.Queue(maxsize=5)
	num_workers = min(pargs.threads, mp.cpu_count() // 2)
	workers = []
	
	for _ in range(num_workers):
		p = mp.Process(target=worker, args=(queue,))
		p.start()
		workers.append(p)
	
	batch_size = 10
	for i in range(0, len(samples), batch_size):
		wait_for_memory()
		for sample in samples[i:i + batch_size]:
			queue.put((sample, pargs.threads_per_sample, pargs.tools, pargs.species))
		time.sleep(0.1)  # Small delay to allow processing and free memory

	# Send termination signals
	for _ in range(num_workers):
		queue.put(None)
	
	for p in workers:
		p.join()
		
	
def drop_outliers(data, column_method_pairs):
	# Create a copy to avoid modifying the original dataframe
	
	# Dictionary to store valid indices for each outlier removal step
	valid_indices = {col: data.index for col, _ in column_method_pairs}

	for column, method in column_method_pairs:
		# Ensure numeric dtype
		data.loc[:, column] = pd.to_numeric(data[column], errors='coerce')
		
		
		Q1 = data[column].quantile(0.25)
		Q3 = data[column].quantile(0.75)
		IQR = Q3 - Q1

		if method == "high":
			valid_indices[column] = data[data[column].ne("") & (data[column] <= Q3 + 1.5 * IQR)].index
		elif method == "low":
			valid_indices[column] = data[data[column].ne("") & (data[column] >= Q1 - 1.5 * IQR)].index
		elif method == "middle":
			valid_indices[column] = data[data[column].ne("") &  (data[column] >= Q1) & (data[column] <= Q3)].index

	# Keep only rows that passed **all** outlier filtering steps
	common_indices = sorted(set.intersection(*map(set, valid_indices.values())))
	return data.loc[common_indices]

def filter_table(typing_table, filtered_table, species):
	##if os.path.isfile(filtered_table):
	##	msg(f"{filtered_table} is ready, skip filtering", onscreen=True)
	##	return

	msg(f"Filtering {typing_table}", onscreen=True, color=Color.YELLOW)

	# Load the data
	df_original = pd.read_csv(typing_table, sep="\t", dtype=str).fillna("")

	# Extract and keep SPA genomes before applying any filters (only for stapha)
	df_spa_keep = pd.DataFrame()  # Default empty DataFrame
	if species == "stapha":
		df_spa_keep = df_original[df_original["Genome"].astype(str).str.startswith("SPA")].copy()
		df_original = df_original[~df_original["Genome"].astype(str).str.startswith("SPA")]

	# Compute derived columns
	df_original.loc[:, 'N_count/genome_size'] = df_original['N_count'].astype(float) / df_original['genome_size'].astype(float)
	df_original['mlst'] = df_original['mlst'].astype(str).str.replace(r'\D', '', regex=True)
	df_original["kraken2_taxid_freq"] = pd.to_numeric(df_original["kraken2_taxid_freq"], errors="coerce")
	df_original["busco"] = pd.to_numeric(df_original["busco"], errors="coerce")
	df_original["genome_size"] = pd.to_numeric(df_original["genome_size"], errors="coerce")

	# Define outlier removal rules
	outlier_rules = [
		('kraken2_taxid_freq', 'high'),
		('N_count/genome_size', 'low'),
		('contig_number', 'low'),
		('genome_size', 'high'),
		('N95', 'high'),
		('N50', 'high'),
		('gc_content', 'middle')
	]

	# Step 1: Apply outlier removal
	df_cleaned = drop_outliers(df_original, outlier_rules)

	# Determine kraken_taxid based on species
	kraken_taxid = "562" if species == "ecoli" else "1280" if species == "stapha" else ""

	# Step 2: Apply filtering criteria after outlier removal
	rules = (
		(df_cleaned['mlst'].ne("")) &  # Exclude empty and NA values
		(df_cleaned['kraken2_taxid'].astype(str) == kraken_taxid) &  # Ensure correct taxonomy
		(df_cleaned['busco'].astype(float) >= 95)  # Minimum BUSCO completeness
	)

	# Add the coverage condition only for "ecoli"
	if species == "ecoli":
		if 'Average Coverage' in df_cleaned.columns:
			rules &= df_cleaned['Average Coverage'].astype(float) >= 25  # Minimum coverage threshold

	df_filtered = df_cleaned[rules].copy()

	# Shuffle rows to avoid bias in selection
	df_filtered = df_filtered.sample(frac=1, random_state=42).reset_index(drop=True).fillna("")

	# Assign _priority and _keep flags
	df_filtered = pd.concat([
		df_filtered,
		pd.DataFrame({"_priority": 0, "_keep": 0}, index=df_filtered.index)
	], axis=1).copy()

	if species == "ecoli":
		df_filtered.loc[
			(df_filtered["H-type"].ne("")) & (df_filtered["O-type"].ne("")) &
			(~df_filtered["H-type"].str.contains(r'\|', na=False)) & 
			(~df_filtered["O-type"].str.contains(r'\|', na=False)), 
			"_priority"
		] = 1

	# Step 4: Sort by keep, priority, kraken2_taxid_freq, busco, genome_size
	df_sorted = df_filtered.sort_values(
		by=["_keep", "_priority", "kraken2_taxid_freq", "busco", "genome_size"],
		ascending=[False, False, False, False, False]
	)

	# Step 5: Apply custom duplicate filtering
	df_keep = df_sorted[df_sorted["_keep"] == 1]  # Always keep these rows
	if "BioSample" in df_sorted.columns:
		df_remaining = df_sorted[df_sorted["_keep"] != 1].drop_duplicates(subset=["BioSample"], keep="first")
	else:
		df_remaining = df_sorted[df_sorted["_keep"] != 1]

	# Merge back SPA genomes with the filtered dataset
	df_final = pd.concat([df_spa_keep, df_keep, df_remaining]).drop(columns=["_priority", "_keep"], errors="ignore")

	# Save the filtered table
	df_final.to_csv(filtered_table, index=False, sep="\t")
	msg(f"Filtered data saved to {filtered_table}", onscreen=True)




def create_prevalence_table(intable, outtable, frequent_types, species):
	##if os.path.isfile(outtable):
	##	msg(f"{outtable} is ready, skipping prevalence analysis", onscreen=True)
	df = pd.read_csv(intable, sep="\t")

	# Define species-specific combined type
	if species == "ecoli":
		df['combined_type'] = "ST" + df[['mlst', 'H-type', 'O-type']].astype(str).agg('_'.join, axis=1)
	elif species == "stapha":
		df['combined_type'] = "ST" + df[['mlst', 'Capsule type']].astype(str).agg('_'.join, axis=1)
	else:
		raise ValueError("Invalid species. Use 'ecoli' or 'stapha'.")

	# Create prevalence table by counting occurrences
	if "country" in df.columns:
		prevalence_table = df.pivot_table(index='country', columns='combined_type', aggfunc='size', fill_value=0)
		prevalence_table["Total"] = prevalence_table.sum(axis=1)
		prevalence_table.loc["Total"] = prevalence_table.sum()
		# Save full prevalence table
		prevalence_table.to_csv(outtable, sep="\t")
		msg(f"Ready with {outtable}", onscreen=True, color=Color.CYAN)	

		# Extract frequent types (at least 10 occurrences)
		frequent_types_df = prevalence_table.loc["Total"].drop("Total", errors="ignore").reset_index()
		frequent_types_df = frequent_types_df.rename(columns={"index": "combined_type", "Total": "count"})

		# Apply filtering conditions
		frequent_types_df = frequent_types_df[
			(frequent_types_df["count"] >= 10) &  # Keep only types occurring at least 10 times
			(~frequent_types_df["combined_type"].str.contains(r'\|', na=False)) &  # Remove rows with "|"
			(~frequent_types_df["combined_type"].str.contains("nan", na=False))  # Remove rows with "nan"
		].sort_values(by="count", ascending=False)

		# Save frequent types table
		frequent_types_df.to_csv(frequent_types, sep="\t", index=False)
		msg(f"Ready with {frequent_types}", onscreen=True, color=Color.CYAN)



def merge_str_out(tool_output, tool_name, samples, outtable):
	rows = [["Genome", tool_name]]
	for sample in samples:
		src = tool_output.replace("*",sample.genome)
		if os.path.isfile(src) and os.path.getsize(src):
			with open(src) as f:
				out = f.read().strip()
		else:
			out = "NA"
		rows.append([sample.genome, out])
	with open(outtable, "w") as g:
		wtr = csv.writer(g, delimiter="\t")
		wtr.writerows(rows)

def merge_tsv_out(tool_output, tool_name, samples, outtable, add_toolname=False, sort = False):
	data_frames = []
	all_columns = OrderedSet(["Genome"])
	for sample in samples:
		src = tool_output.replace("*",sample.genome)
		if os.path.isfile(src) and os.path.getsize(src):
			try:
				df = pd.read_csv(src, sep = "\t")
				all_columns.update(df.columns)
			except Exception as e:
				df = pd.DataFrame()
		else:
			df = pd.DataFrame()
		df.insert(0, "Genome", sample.genome)
		data_frames.append(df)
	if not all_columns:
		all_columns = ["Genome"]
	
	if sort:
		all_columns = ["Genome"] + sorted(col for col in all_columns if col != "Genome")
	
	if data_frames:
		final_df = pd.concat([df.reindex(columns=all_columns, fill_value="NA") for df in data_frames], ignore_index=True)
		if add_toolname:
			final_df.columns = ["Genome"] + [f"{tool_name}|{col}" for col in final_df.columns if col != "Genome"]
		final_df.to_csv(outtable, sep="\t", index=False)

def collect_results_for_tool(tool_name, tool_output, tool_outtype, force = False, typedir="types", sort = False, add_toolname = False, prefix="samples", samples=None, outtable=None, ):
	if outtable is None:
		outtable = os.path.join(typedir,f"{prefix}_{tool_name}.tsv")
	
	if not force and os.path.isfile(outtable):
		msg(f"{tool_name}: skipping collection, {outtable} already exists", onscreen=True, color = Color.BLUE)
		return
	msg(f"Collecting results for {tool_name}", onscreen=True, color=Color.YELLOW)
	
	if tool_outtype == "str":
		merge_str_out(tool_output, tool_name, samples, outtable)
	elif tool_outtype == "tsv":
		merge_tsv_out(tool_output, tool_name, samples, outtable, add_toolname, sort)
	
	msg(f"{tool_name}: typing results are written to {outtable}", onscreen=True, color=Color.GREEN)

def collect_results_for_all_tools(tools, samples, threads, force, typedir, prefix):
	arg_list = [(tool.name, tool.output, tool.outtype, force, typedir, tool.sort, tool.add_toolname, prefix, samples,) for tool in tools]
	if debug:
		for args in arg_list:
			collect_results_for_tool(*args)
	else:
		with mp.Pool(threads) as pool:
			pool.starmap(collect_results_for_tool, arg_list)
			

def initialize_tools(pargs, validate = False, typedir="types"):
	tools, default_tools = set_tools(selected_tools=pargs.tools, species = pargs.species)
	
	if validate:
		msg("Validating tools", onscreen=True, color=Color.YELLOW)
		if not validate_tools(tools):
			exit()
	for tool in tools.values():
		tool.set_module()
	
	return tools, default_tools

def read_incidence_file(incidence_file):
	samples = []
	with open(incidence_file, "r", newline="") as f:
		reader = csv.DictReader(f, delimiter="\t")
		for row in reader:
			genome = row["Genome"]
			tools_to_run = [tool for tool, val in row.items() if tool != "Genome" and (val == "0" or val == 0)]
			sample = Sample(genome=genome)
			sample.assembly = os.path.join("Assemblies", f"{genome}.fna.gz")
			sample.tools_to_run = tools_to_run
			samples.append(sample)
	return samples

def determine_samples(pargs, default_tools=None):
	all_samples = read_sample_table(pargs.samples, pargs.exclude_samples)
	if not all_samples:
		return []

	# If default_tools is given (i.e. for typing), determine tools_to_run
	if default_tools:
		tool_list = pargs.tools if pargs.tools else default_tools
		for sample in all_samples:
			sample.tools_to_run = []
			for tool in tool_list:
				tool_output_path = os.path.join("types", tool, f"{sample.genome}.{tool}.tsv")
				if not (os.path.exists(tool_output_path) or
				        (tool == "orf_predict" and os.path.exists(os.path.join("proteins", f"{sample.genome}.faa")))):
					sample.tools_to_run.append(tool)
	else:
		for sample in all_samples:
			sample.tools_to_run = []  # still needed for compatibility

	return all_samples

def filter_pending_samples(all_samples):
	pending_samples = [s for s in all_samples if s.tools_to_run]
	total_tools = sum(len(s.tools_to_run) for s in pending_samples)
	msg(f"{len(pending_samples)} samples will be analysed, and {total_tools} tools will be run in total.", onscreen=True, color=Color.MAGENTA)
	return pending_samples

def run_analysis(tools, pending_samples, pargs, typedir):
	if pargs.collect:
		return
	print_tools(tools)
	install_databases(tools)
	process_all_samples(pending_samples, pargs, typedir)


def merge_all_results(tools, outtable, samples=None, force=False, typedir="types", prefix="samples"):
	#!if not force and os.path.isfile(outtable):
	#!	msg(f"Skip merging, as {outtable} exists")
	#!	return
	msg(f"Merging all typing results", onscreen=True, color = Color.YELLOW)
	merged_df = None
	for tool in tools:
		result_path = os.path.join(typedir, f"{prefix}_{tool.name}.tsv")
		if os.path.isfile(result_path):
			df = pd.read_csv(result_path, sep="\t", dtype=str)
			if merged_df is None:
				merged_df = df
			else:
				merged_df = pd.merge(merged_df, df, on="Genome", how="outer")
	
	if merged_df is not None:
		if samples is not None:
			merged_df = merged_df[merged_df["Genome"].isin([sample.genome for sample in samples])]
		merged_df.fillna("", inplace=True)
		merged_df.to_csv(outtable, sep="\t", index=False)
		msg(f"Merged results saved to {outtable}", onscreen=True, color=Color.GREEN)

def merge_results(tools, all_samples, typing_table, threads, force, typedir="types", prefix="samples"):
	tools_to_collect = [tool for tool in tools.values() if tool.outtype != "-"]
	collect_results_for_all_tools(tools_to_collect, all_samples, threads, force, typedir, prefix)
	merge_all_results(tools_to_collect, typing_table, force=force, typedir=typedir, prefix=prefix)


def merge_metadata_to_typing_table(typing_results_name, metadata_tables_and_keys, outtable, species=None):
	if os.path.isfile(outtable):
		msg(f"{outtable} is ready, skip merging", onscreen=True, color=Color.BLUE)
		return
	msg(f"Reading {typing_results_name}", onscreen=True, color=Color.YELLOW)
	typing_results = pd.read_csv(typing_results_name, sep="\t", dtype=str).fillna("")
	for tpl in metadata_tables_and_keys:
		msg(f"Merging {tpl[0]} to result", onscreen=True, color=Color.GREEN)
		additional_df = pd.read_csv(tpl[0], sep="\t", dtype=str).fillna("")
		if len(tpl) == 2:
			key = tpl[1]
			typing_results = typing_results.merge(additional_df, on=key, how="left").fillna("")
		elif len(tpl) == 3:
			left, right = tpl[1:]
			typing_results = typing_results.merge(additional_df, left_on=left, right_on=right, how="left").fillna("")
	
	if 'country' in typing_results.columns and 'UNRegion' not in typing_results.columns:
		typing_results['UNRegion'] = typing_results['country'].apply(lambda x: coco.convert(x, to="UNRegion") if pd.notna(x) else "")
	
	if species == "ecoli":
		if 'Isolation source' in typing_results.columns and 'papG' in typing_results.columns:
			typing_results['UPEC'] = (typing_results['Isolation source'] == 'urine') & typing_results['papG'].str.contains('papgII', na=False)	
		
	typing_results.to_csv(outtable, sep="\t", index=False)
	msg(f"Ready with {outtable}", onscreen=True, color=Color.CYAN)


def prepare_tables_for_tree(typing_table, sample_table, outdir="tree/input"):
	# Load the table
	
	df = pd.read_csv(typing_table, sep="\t", dtype=str).fillna("")
	sample_df = pd.read_csv(sample_table, sep="\t", dtype=str).fillna("")
	df = df.merge(sample_df, how="left", on="Genome")

	# Rename "Genome" column to "assembly"
	df.rename(columns={"Genome": "assembly", "Assembly": "assembly_path"}, inplace=True)
	df["assembly_path"] = df["assembly_path"].map(os.path.abspath)

	# Ensure R1_path and R2_path columns exist
	for col in ["R1_path", "R2_path"]:
		if col not in df.columns:
			df[col] = ""
	
	invalid = (	(df["mlst"] == "") | df["mlst"].str.contains(r"\|") )
	df_filtered = df[~invalid]
	
	if not os.path.isdir(outdir):
		mkdir_force(outdir)
	
	mlst_list = []
	for mlst, group in df_filtered.groupby("mlst"):
		if len(group) >= 10:
			mlst_list.append(mlst)
			filename = os.path.join(outdir, f"typing_results.ST{mlst}.tsv")
			group.to_csv(filename, sep="\t", index=False)
	return mlst_list

def run_treebuilder_pipeline(mlst_list, indir = "tree/input", outdir="tree/trees", config="config-prophyl.yaml"):
	mkdir_force(outdir)
	for mlst in mlst_list:
		tree_dir = os.path.join(outdir, f"ST{mlst}")
		tree_file = os.path.join(tree_dir, "final_tree.nwk")
		if os.path.isfile(tree_file):
			msg(f"{tree_file} is already done, skipping nextflow for {mlst}", onscreen=True,color=Color.YELLOW)
			continue
		msg(f"Running nextflow for {mlst}", onscreen=True)
		in_tsv = os.path.join(indir, f"typing_results.ST{mlst}.tsv")
		run_command(["bash", "./prophyl/nextflow", "run", "-ansi-log", "false", "./prophyl/build_tree.nf", "-profile", "cluster", "--assemblies", os.path.abspath(in_tsv), "--resdir", tree_dir, "-params-file", os.path.abspath(config)])

def create_single_tree_plot(mlst, metadir, folder):
	tree_file = os.path.join(folder, f"ST{mlst}", "final_tree.nwk")
	out_pdf = os.path.join(folder, f"ST{mlst}.final_tree.pdf")
	metadata = os.path.join(metadir, f"typing_results.ST{mlst}.tsv")
	msg(f"Drawing tree for {mlst}", onscreen=True)
	TREE_SCRIPT = os.path.join(SCRIPT_DIR, "tree_drawing.R")
	run_command(["Rscript", TREE_SCRIPT, "-t", tree_file, "-m", metadata, "-o", out_pdf], container=os.path.join(CONTAINER_DIR, "mesti90-treeplot_r.1.0.sif"))
	msg(f"Ready with {out_pdf}", onscreen=True)

def plot_trees(mlst_list, threads, metadir="tree/input", folder="tree/trees"):
	input_dir = Path(folder)
	args = [(mlst, metadir, folder,) for mlst in mlst_list]
	with mp.Pool(threads) as pool:
		pool.starmap(create_single_tree_plot, args)
	msg("✅ Tree plots are ready", onscreen=True)


#H-type
#O-type
#
#Continent
#
#country
#we need metadata_filtered


def run_typing_pipeline(pargs, tools, typing_table, typedir, all_samples):
	if not all_samples:
		return
	pending_samples = filter_pending_samples(all_samples)
	run_analysis(tools, pending_samples, pargs, typedir)

def collect_typing_results(pargs, default_tools, typedir, resdir, typing_table, filtered_table, all_samples):
	merge_results(default_tools, all_samples, typing_table, pargs.threads, pargs.force, typedir, prefix=pargs.prefix)
	
	return # Currently metadata addition is suppressed
	prevalence_table = os.path.join(resdir, f"2_{pargs.prefix}_typing_results_filtered_prevalence.tsv")
	frequent_types = os.path.join(resdir, f"3_{pargs.prefix}_typing_results_filtered_frequent_types.tsv")
	typing_table_with_metadata = os.path.join(resdir, f"0_{pargs.prefix}_typing_results.metadata.tsv")
	if pargs.species == "ecoli":
		mkdir_force("Statistics")
		stat_table = "Statistics/merged_stats.tsv"
		collect_results_for_tool(tool_name="stats", tool_output="Statistics/*.stats.tsv", tool_outtype="tsv", samples=all_samples, outtable=stat_table, typedir=typedir, prefix=pargs.prefix)
		#table1 = "Metadata/biosamples.dates.locations.tsv"
		#table2 = "Metadata/urinary.selected_biosamples.sources_and_keywords.20250307.tsv"
		tables_to_merge = [(stat_table, "Genome",)] #,(table1,"BioSample",),(table2,"BioSample")]
		
	elif pargs.species == "stapha":
		table1 = "Metadata/genomes_biosamples.tsv"
		table2 = "Metadata/genomes.dates_and_locations.20250319.tsv"
		tables_to_merge = [(table1, "Genome",),(table2, "Genome",)]
	
	merge_metadata_to_typing_table(typing_table, tables_to_merge, typing_table_with_metadata, species=pargs.species)
	filter_table(typing_table_with_metadata, filtered_table, species=pargs.species)
	create_prevalence_table(filtered_table, prevalence_table, frequent_types, pargs.species)
	
	
def create_tree(pargs, filtered_table):
	if pargs.species=="ecoli":
		INPUT_DIR = "tree/input"
		TREE_DIR = "tree/trees"
		mlst_list = prepare_tables_for_tree(filtered_table, pargs.samples, outdir = INPUT_DIR)
		run_treebuilder_pipeline(mlst_list, indir = INPUT_DIR, outdir=TREE_DIR, config="config-prophyl.yaml")
		plot_trees(mlst_list, pargs.threads, metadir = INPUT_DIR, folder=TREE_DIR)

def main(args=None):
	global debug
	pargs = parse_args(args)
	debug = pargs.debug
	setup_environment()
	init_logging()
	
	resdir = "results"
	typedir = "types"
	singu_tmp = "/node10_R10/singularity_tmp"
	for item in [resdir, typedir, singu_tmp]:
		mkdir_force(item)
	typing_table = os.path.join(resdir, f"{pargs.prefix}_typing_results.tsv")
	filtered_table = os.path.join(resdir, f"1_{pargs.prefix}_typing_results_filtered.tsv")
	
	
	
	do_typing = pargs.typing or not (pargs.typing or pargs.collect or pargs.tree)
	do_collect = pargs.collect or not (pargs.typing or pargs.collect or pargs.tree)
	do_tree = pargs.tree or not (pargs.typing or pargs.collect or pargs.tree)

	
	msg(f"🧪 Typing: {do_typing}, 📊 Collect: {do_collect}, 🌲 Tree: {do_tree}", onscreen=True)
	
	if do_typing or do_collect:
		tools, default_tools = initialize_tools(pargs, validate=False, typedir=typedir)
	else:
		tools, default_tools = None, None
	
	all_samples = determine_samples(pargs, default_tools)
	if not all_samples:
		return
	
	if pargs.tree and not do_collect:
		msg("⚠️  Warning: running tree without collection — make sure filtered table exists!", onscreen=True)
	
	if do_typing:
		run_typing_pipeline(pargs, tools, typing_table, typedir, all_samples)
	if do_collect:
		collect_typing_results(pargs, default_tools, typedir, resdir, typing_table, filtered_table, all_samples)
	if do_tree:
		create_tree(pargs, filtered_table)


	
if __name__ == "__main__":
	main()

