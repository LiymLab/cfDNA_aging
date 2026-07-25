#!/public/home/yangshen/anaconda3/envs/yss/
import pysam,argparse
from multiprocessing import Pool
from subprocess import call

parser = argparse.ArgumentParser(description="This script is to call celfeer counts from astair summarise for TAPS-like [change: Shen Yang]")
parser.add_argument("-i","--input",metavar="",type=str,help = "the input bam file which is sorted and indexed ")
parser.add_argument("-r","--region",metavar="",type=str,help = "the regions bed file in hg38")
parser.add_argument("-s","--summarize",metavar="",type=str,help = "the astair summarize output file which count the CpG methylated ratio on read-level")
parser.add_argument("-@","--threads",metavar="",type=int,help = "number of additional threads to use")
parser.add_argument("-p","--prefix",metavar="",type=str,help = "the prefix of the output file")
parser.add_argument("-d","--directory",metavar="",type=str,help = "the output directory")
args = parser.parse_args()

input_path = args.input
region_path = args.region
summarize_path = args.summarize
threads = args.threads
prefix = args.prefix
directory = args.directory


#ratio assign
def ratio_assign(meth_ratio):
	if 0.125 <= meth_ratio < 0.375:	
		out_str = '0.25'
	elif 0.375 <= meth_ratio < 0.625:
		out_str = '0.5'
	elif 0.625 <= meth_ratio < 0.875:
		out_str = '0.75'
	elif 0.875 <= meth_ratio <= 1:
		out_str = '1'
	else:
		out_str = '0'
	return out_str

call("echo begin...",shell = True)
#merge and sort astair cpg txt
call("awk '{if(NR>1){print $4,$5,$1,$3,$11,$6}}' " +  summarize_path + \
	" | awk '{if(($6==99 || $6==147) && ($5==\"+\")) {print $0} else if(($6==83 || $6==163) && ($5==\"-\")) {print $0}}' | awk '{print $1,$2,$3,$4,$6}' | sort -k1,1 -k5,5 | uniq > " + directory + "/" + prefix + "_summarize_tmp.txt",shell = True)
meth_dict = {}
summarize_count = 0
with open(directory + "/" + prefix + "_summarize_tmp.txt",'r') as file:
	meth_count = 0
	total_count = 0
	prev = ""
	prev_flag = ""
	for line in file:
		line = line.strip().split()
		id = line[0]
		meth = line[1]
		flag = str(line[4])
		if (prev != id) | (prev_flag !=flag):
			if total_count >=3:
				meth_dict[prev + '_' + prev_flag] = ratio_assign(meth_count/total_count)
			meth_count = 0
			total_count = 0
			prev = id
			prev_flag = flag
		total_count += 1
		if meth == "1":
			meth_count += 1
		#log for summarize
		summarize_count = summarize_count + 1
		if summarize_count % 1000000 ==0:
			call("echo " + str(summarize_count)+" lines has done", shell = True)
#determine the ownership of cross-border reads in two adjacent regions
def reads_select(region_start, region_end, read_start, read_end, proportion):
    read_length = int(read_end) - int(read_start)
    
    # Initialize read_inter_length with a default value
    read_inter_length = 0

    if (read_start >= region_start) and (read_end <= region_end):
        read_inter_length = read_length
    elif (read_start < region_start) and (read_end > region_end):
        read_inter_length = region_end - region_start
    elif (read_start >= region_start) and (read_end > region_end):
        read_inter_length = region_end - read_start
    elif (read_start < region_start) and (read_end <= region_end):
        read_inter_length = read_end - region_start
    else:
        # Handle unexpected cases or add a default behavior
        read_inter_length = 0  # Default value or adjust as needed

    return read_inter_length / read_length >= proportion


#call 5 counts celfeer
#call("samtools bedcov " + region_path + " " + input_path + " | awk '$5>0{print $1,$2,$3,$4}' OFS='\t' > " + directory + "/" + prefix + ".tmp.bed",shell = True)
def call_celfeer(line):
	line = line.strip().split()
	region_chr = line[0]
	region_start = int(line[1])
	region_end = int(line[2])
	region = line[3]
	bam = pysam.AlignmentFile(input_path,'rb')
	region_dict = {}
	region_dict[region] = {'0':0,'0.25':0,'0.5':0,'0.75':0,'1':0}
	for read in bam.fetch(contig=region_chr,start=region_start,end=region_end):
		if read.isize != 0:
			istart = read.reference_start
			iend = read.reference_end
			select_1 =  reads_select(region_start,region_end,istart,iend,0.5)
			select_2 = (read.query_name+'_'+str(read.flag)) in meth_dict.keys()
			if select_1 & select_2:
				region_dict[region][meth_dict[read.query_name+'_'+str(read.flag)]] += 1
	return region_dict

#parallel computing
if __name__ == '__main__':
	with open(region_path,"r") as file: #directory + "/" + prefix + ".tmp.bed"
		pool = Pool(threads)
		region_list = pool.map(call_celfeer,file)
		pool.close()
		pool.join()

#output result file
with open(directory + "/" + prefix + "_TAPs.txt",'w') as out_file:
	out_file.write("region,0,0.25,0.5,0.75,1\n")
	for region_dict in region_list:
		region = list(region_dict.keys())[0]
		v0 = str(list(region_dict[region].values())[0])
		v25 = str(list(region_dict[region].values())[1])
		v50 = str(list(region_dict[region].values())[2])
		v75 = str(list(region_dict[region].values())[3])
		v100 = str(list(region_dict[region].values())[4])
		out_file.write(region + " " + v0 + " " + v25 + " " + v50 + " " + v75 + " " + v100 + " \n")
out_file.close()
call("rm " + directory + "/" + prefix + "*tmp*",shell = True)
