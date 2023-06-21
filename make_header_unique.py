import numpy as np
import pandas as pd


# In[ ]:


import sys
import os
import random

from optparse import OptionParser


#def prepare_options(parser):

parser = OptionParser()

parser.add_option("-d", "--df_path", dest="df_path",
          help="Output FILE", metavar="FILE")
parser.add_option("-n", "--name", dest="name",
          help="Output FILE", metavar="FILE")

(options, args) = parser.parse_args()

df_path = options.df_path
name = options.name

def makeHeaderUnique(df_path):
	df = pd.read_csv(df_path, sep='\t')
	stack = set()
	for column in df.columns:
		counter = 1
		if column in stack:
			new_column = "{}.{}".format(column, counter)
		else:
			new_column = column
		yield new_column
		stack.add(new_column)

print(df_path)

new_column_list=list(makeHeaderUnique(df_path))
temp = list()
df = pd.DataFrame(temp, columns=new_column_list)

df.to_csv(name + "_new_header.tsv", sep='\t')
