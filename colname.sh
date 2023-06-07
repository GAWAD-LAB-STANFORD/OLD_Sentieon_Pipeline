#!/bin/bash
#

TSV=$1
NUM=$2
cut -f $NUM -d $'\t' $TSV | head -n 1
