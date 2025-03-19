import pandas as pd

def load_cardresblast(file_path):
	"""Loads the cardresblast file and splits the resistance annotations."""
	df = pd.read_csv(file_path, sep='\t', header=None, names=['Genome', 'cardresblast'])
	df['cardresblast'] = df['cardresblast'].str.split(';')
	return df.explode('cardresblast').dropna()

def load_cardres_info(file_path):
	"""Loads the CARD resistance information file."""
	return pd.read_csv(file_path, sep='\t')

def classify_resistance(cardres_df, card_info_df):
	"""Classifies genomes based on antibiotic resistance mechanisms."""
	resistance_classes = {
		'Aminoglycosides': 'aminoglycoside antibiotic',
		'Cephamycins': 'cephamycin',
		'Fluoroquinolones': 'fluoroquinolone',
		'Folate Pathway Antagonists': 'folate pathway',
		'Glycylcyclines': 'glycylcyclines',
		'Monobactams': 'monobactams',
		'Penicillins': 'penam',
		'Phenicols': 'phenicol',
		'Phosphonic Acids': 'phosphonic acid',
		'Polymyxins': 'polymyxin',
		'Tetracyclines': 'tetracycline'
	}
	
	cardres_df['cardresblast'] = cardres_df['cardresblast'].astype(str)
	merged_df = cardres_df.explode('cardresblast').merge(
		card_info_df, left_on='cardresblast', right_on='ID', how='left'
	)
	
	# Create resistance classification table
	resistance_table = merged_df.groupby('Genome').apply(
		lambda group: pd.Series({
			key: any(group['CARD|Drug Class'].dropna().str.contains(value, case=False, na=False))
			for key, value in resistance_classes.items()
		})
	).astype(int)
	
	# Apply the aminoglycoside rule based on enzymatic modification
	aminoglycoside_condition = (
		merged_df['CARD|Drug Class'].str.contains('aminoglycoside antibiotic', case=False, na=False) &
		merged_df['CARD|Resistance Mechanism'].str.contains('Enzymatic modification', case=False, na=False)
	)
	aminoglycoside_resistance = merged_df.loc[aminoglycoside_condition, ['Genome']].drop_duplicates()
	resistance_table.loc[aminoglycoside_resistance['Genome'], 'Aminoglycosides'] = 1
	
	# Compute MDR (Multi-Drug Resistance) if at least 3 antibiotic resistances are present
	resistance_table['MDR'] = (resistance_table.sum(axis=1) >= 3).astype(int)
	
	return resistance_table

def main():
	cardresblast_file = "types/cardresblast.tsv"
	cardres_info_file = "/node8_R10/kintses_lab/databases/cardres/v250203/cardres_info.tsv"
	
	cardres_df = load_cardresblast(cardresblast_file)
	card_info_df = load_cardres_info(cardres_info_file)
	
	resistance_table = classify_resistance(cardres_df, card_info_df)
	
	# Save to file
	resistance_table.to_csv("resistance_table.tsv", sep='\t')
	
	# Display
	import ace_tools as tools
	tools.display_dataframe_to_user("Antibiotic Resistance Table", resistance_table)

if __name__ == "__main__":
	main()
