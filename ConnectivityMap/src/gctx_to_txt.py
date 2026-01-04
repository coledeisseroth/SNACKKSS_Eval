#Parse all of the expression levels for one measured gene (given via its Entrez ID)
import sys
from cmapPy.pandasGEXpress.parse import parse
gctxfile = sys.argv[1]
gene = sys.argv[2]
data = parse(gctxfile)
conditions = list(data.col_metadata_df.index)
for condition in conditions: print(condition + "\t" + str(data.data_df.loc[gene][condition]))

