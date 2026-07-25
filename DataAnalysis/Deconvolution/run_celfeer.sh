#!/bin/bash

# CelFEER_deconvolution
# For data of different distributions, the workflow is the same

workplace = 'path/workplace' # the path for storing input files

# Deconvolution
# full_input_data: input file for deconvolution
# output: folder storing deconvolution results
python celfeer/scripts/celfeer.py ${workplace}/full_data_input ${workpalce}/output 758
