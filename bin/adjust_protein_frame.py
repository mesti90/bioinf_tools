#!/usr/bin/env python3

import argparse
from Bio import SeqIO

def parse_args():
	parser = argparse.ArgumentParser(description="Find best alignment offset using known wild-type anchor AAs.")
	parser.add_argument("--query", help="FASTA file or plain sequence of query protein (possibly misaligned)",default="fimH.faa")
	parser.add_argument("--anchors", help="Anchor AA positions in format 66:G,70:N (or file: one per line)",default="27:V,66:G,70:N,78:S,119:A,163:V,242:A")
	parser.add_argument("--max-offset", type=int, help="Maximum offset to test (default: auto)")
	parser.add_argument("--ref-len", type=int, help="Expected length of alignment window (default: max anchor pos)")
	parser.add_argument("--output", help="Drop the part of the sequence before the offset")
	return parser.parse_args()


def parse_anchor_file(path_or_string):
	"""
	Parses anchor input from a comma-separated string or a text file.

	Input format examples:
	- As a string: "66:G,70:N,78:S"
	- As a file: each line like "66:G"

	Returns:
	Dictionary {int position (1-based): str expected_aa}
	"""
	anchors = {}
	if path_or_string.endswith(".txt"):
		with open(path_or_string) as f:
			lines = f.readlines()
	else:
		lines = path_or_string.split(",")
	for line in lines:
		line = line.strip()
		if not line or line.startswith("#"):
			continue
		parts = line.split(":")
		if len(parts) != 2 or not parts[0].isdigit():
			continue
		anchors[int(parts[0])] = parts[1]
	return anchors

def find_best_alignment_frame(query_seq, anchor_sites, ref_len=None, max_offset=None):
	"""
	Slides the query sequence to find the best alignment offset that maximizes
	anchor matches against known wild-type AAs.

	Args:
	  query_seq (str): the full query protein sequence (no gaps)
	  anchor_sites (dict): {1-based position in reference: expected AA}
	  ref_len (int, optional): expected alignment window length
	  max_offset (int, optional): maximum offset to scan

	Returns:
	  (offset, score, found)
	  - offset (int): best offset into query sequence
	  - score (int): number of anchor positions that matched
	  - found (dict): {position: observed AA at that offset}
	"""

	max_score = -1
	best_offset = 0
	best_found = {}

	if ref_len is None:
		ref_len = max(anchor_sites.keys())
	if max_offset is None:
		max_offset = len(query_seq) - ref_len

	for offset in range(max_offset + 1):
		score = 0
		found = {}
		for pos, expected in anchor_sites.items():
			qpos = offset + pos - 1
			if qpos < len(query_seq):
				actual = query_seq[qpos]
				found[pos] = actual
				if actual == expected:
					score += 1
		if score > max_score:
			max_score = score
			best_offset = offset
			best_found = found

	return best_offset, max_score, best_found

def main():
	"""
	Command-line entry point for running the alignment frame detection.

	Accepts:
	  --query: protein sequence (FASTA or plain string)
	  --anchors: anchor AAs (comma string or file)
	  --max-offset: optional limit on offset scan
	  --ref-len: expected alignment window size

	Prints:
	  - Best offset
	  - Anchor match score
	  - Per-position match/mismatch summary
	"""
	
	args = parse_args()

	# Load query sequence
	if args.query.endswith(".fasta") or args.query.endswith(".faa"):
		rcd = next(SeqIO.parse(args.query, "fasta"))
		seq = str(rcd.seq)
		name = rcd.name
	else:
		seq = args.query.strip()
		name = "seq"

	anchors = parse_anchor_file(args.anchors)
	offset, score, found = find_best_alignment_frame(seq, anchors, args.ref_len, args.max_offset)

	print(f"Best offset: {offset}")
	print(f"Anchor match score: {score} / {len(anchors)}")
	print("Anchor check:")
	for pos in sorted(anchors.keys()):
		actual = found.get(pos, "-")
		expected = anchors[pos]
		status = "✓" if actual == expected else "✗"
		print(f"  Pos {pos:>3}: {actual} (expected {expected}) {status}")
	if args.output is None:
		args.output = f"{args.query.rsplit('.',1)[0]}.offset.faa"
	with open(args.output,"w") as g:
		g.write(f">{name}\n{seq[offset:]}\n")
	print(f"The truncated sequence is printed here: {args.output}")
	

if __name__ == "__main__":
	main()
