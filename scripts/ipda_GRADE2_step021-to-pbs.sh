#!/bin/bash

version="1.0.02"
usage(){
echo "
Written by Isabela Almeida
Based on
  - Mainá Bitar's 'GRADE (Basic Rnaseq Analysis IN) PBS'
  - Isabela Almeida's 'HyDRA (Hybrid de novo RNA assembly) pipeline'
Created on May 30, 2024
Last modified on Dec 01, 2026
Version: ${version}

Description: Write and submit PBS jobs for step 011 of the
GRADE2 PBS 2.0 pipeline (General RNAseq Analysis for Differential Expression version 2).

Usage: bash ipda_GRADE2_step021-to-pbs.sh -i "path/to/input/files" -p "PBS stem" -e "email" -m INT -c INT -w "HH:MM:SS" [-t]

Resources baseline: -m 1 -c 6 -w "02:00:00"

## Input:

-i <path/to/input/files>    Input TSV files including path FROM working
                            directory. This TSV file should contain:
                            
                            Col1:
                            /path/from/working/dir/to/raw/reads/stem
                            of both *1.f* and *2.f* files in individual lines
                            and no full stops.
                            Extensions accepted: .fastq.gz/fq.gz/fastq/fq

                            Col2:
                            /path/from/working/dir/to/raw/reads/stem_*1.f* (line 1)
                            /path/from/working/dir/to/raw/reads/stem_*2.f* (line 2)
                            Extensions accepted: .fastq.gz/fq.gz/fastq/fq

                            Col3:
                            /path/from/working/dir/to/adapters.fasta
                            In order to define which adapter to trim (especially when sequencing
                            details are not fully known) one can consult FastQC results and check
                            for adapter contamination.
                            These are examples of common adapters from 
                            <http://docs.blast2go.com/user-manual/tools-(pro-feature)/fastq-quality-check/#FASTQQualityCheck-AdapterContent>
                            Illumina Universal Adapter: AGATCGGAAGAG (12bp)
                            Nextera Transposase Sequence: CTGTCTCTTATA (12bp)

                            Col4:
                            yes|no|single
                            yes to merge the different lanes of each FASTQ read files
                            no to proceed without merging the lanes - single lane read files.
                            single if single-end-reads provided - this will prompt trimmomatic to run with SE option

                            Col5:
                            stem
                            Output stem - it might be the same as the stem provided in Col1/Col2 or something else.

                            Col6:
                            FLOAT
                            Mean read length of the raw files, used to scale
                            Trimmomatic's MINLEN.

                            It does not matter if same stem 
                            appears more than once on this input file.

-p <PBS stem>               Stem for PBS file names
-e <email>                  Email for PBS job
-m <INT>                    Memory INT required for PBS job in GB
-c <INT>                    Number of CPUS required for PBS job
-w <HH:MM:SS>               Clock walltime required for PBS job
-t                          Flag to run test mode to monitor resource usage.
                            Saves jobstats.db to home folder (check ~/.local/share/jobstats.db).

## Output:

logfile.txt                 Logfile with commands executed and date
PBS files                   PBS files created

Pipeline description:

#   000 Index building (0gffcompare, 1Kallisto, 2RSEM, 3STAR, 4Salmon)
#   010 Quality check raw files (0Bedtools, 1FastQC, 2MultiQC)
#-->020 Trim reads of adapters (1Trimmomatic)
#   030 Quality check trimmed files (1FastQC, 2MultiQC)
#   040 Pseudo align and quantify reads (1Kallisto, 2BASH count tables)
#   050 Align (1STAR, 2SAMtools, 3NovoSort) and quantify reads (4RSEM, 5BASH count tables)
#   060 PSeudo align and quantify reads at isoform level (1Salmon, 2BASH count tables)
#   070 Differential Expression Analysis (1EdgeR)
#   080 Plot counts and draw metrics (1pca, 2metrics)

Please contact Isabela Almeida at mb.isabela42@gmail.com if you encounter any problems.
"
}

## Display help message
if [ -z "$1" ] || [[ $1 == -h ]] || [[ $1 == --help ]]; then
	usage
	exit
fi

#  ____       _   _   _                 
# / ___|  ___| |_| |_(_)_ __   __ _ ___ 
# \___ \ / _ \ __| __| | '_ \ / _` / __|
#  ___) |  __/ |_| |_| | | | | (_| \__ \
# |____/ \___|\__|\__|_|_| |_|\__, |___/
#                             |___/     

## Save execution ID
pid=`echo $$` #$BASHPID

## User name within your cluster environment
user=`whoami`

## Exit when any command fails
set -e

#................................................
#  Input parameters from command line
#................................................

## Get parameters from command line flags
while getopts "i:p:e:m:c:w:th:v" flag
do
    case "${flag}" in
        i) input="${OPTARG}";;       # Input files including path
        p) pbs_stem="${OPTARG}";;    # Stem for PBS file names
        e) email="${OPTARG}";;       # Email for PBS job
        m) mem="${OPTARG}";;         # Memory required for PBS job
        c) ncpus="${OPTARG}";;       # Number of CPUS required for PBS job
        w) walltime="${OPTARG}";;    # Clock walltime required for PBS job
        t) test=true;;               # If running a test, execute jobperft for resources usage info
        h) Help ; exit;;             # Print Help and exit
        v) echo "${version}"; exit;; # Print version and exit
        ?) echo script usage: bash ipda_GRADE2_step021-to-pbs.sh -i path/to/input/files -p PBS stem -e email -m INT -c INT -w "HH:MM:SS" >&2
           exit;;
    esac
done

#................................................
#  Set Logfile stem
#................................................

## Set Logfile stem
# it contains all the executed commands with date/time;
# the output files general metrics (such as size);
# and memory/CPU usage for all executions
thislogdate=$(date +'%d%m%Y%H%M%S%Z')
human_thislogdate=`date`
logfile=logfile_ipda_GRADE2_step021-to-pbs_${thislogdate}.txt

#................................................
#  Required modules, softwares and libraries
#................................................

# Trimmomatic 0.36:
# <http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/Trimmomatic-Src-0.36.zip>
# <http://www.usadellab.org/cms/?page=trimmomatic>
module_trimmomatic=trimmomatic/0.36

# Jobperf 0.1.0:
module_jobperf=jobperf/0.1.0

#................................................
#  Additional settings
#................................................

get_minlen(){
  local len=${1%.*} # drop decimals, e.g. 75.45 -> 75
  if ! [[ $len =~ ^[0-9]+$ ]]; then
    echo "ERROR: read length '${1}' is not a number" >&2
    return 1
  fi
  if   (( len <= 60  )); then echo 25   # 50 bp
  elif (( len <= 90  )); then echo 36   # 75/76 bp
  elif (( len <= 115 )); then echo 50   # 100/101 bp
  elif (( len <= 145 )); then echo 60   # 125 bp
  else                        echo 75   # 150/151 bp
  fi
}

#................................................
#  Set and create output path
#................................................

## Set stem for output directories
outpath_GRADE2021_Trimmomatic="grade021_trim-adapters_Trimmomatic_${thislogdate}"

## Create output directories
mkdir -p ${outpath_GRADE2021_Trimmomatic}

#................................................
#  Print Execution info to user
#................................................

date
echo "## Executing bash ipda_HYDRA_step021-to-pbs.sh"
echo "## This execution PID: ${pid}"
echo
echo "## Given inputs:"
echo
echo "## Input files:                 ${input}"
echo "## PBS stem:                    ${pbs_stem}"
echo "## Email for PBS notifications: ${email}"
echo "## PBS job memory required:     ${mem}"
echo "## PBS job NCPUS required:      ${ncpus}"
echo "## PBS job walltime required:   ${walltime}"
echo
echo "## Outputs created:"
echo
echo "## Output files saved to:       ${outpath_GRADE2021_Trimmomatic}"
echo "## logfile will be saved as:    ${logfile}"
echo

# ____  _             _   _                   
#/ ___|| |_ __ _ _ __| |_(_)_ __   __ _       
#\___ \| __/ _` | '__| __| | '_ \ / _` |      
# ___) | || (_| | |  | |_| | | | | (_| |_ _ _ 
#|____/ \__\__,_|_|   \__|_|_| |_|\__, (_|_|_)
#                                 |___/  

#................................................
#  Print Execution info to logfile
#................................................

exec &> "${logfile}"

date
echo "## Executing bash ipda_HYDRA_step021-to-pbs.sh"
echo "## This execution PID: ${pid}"
echo
echo "## Given inputs:"
echo
echo "## Input files:                 ${input}"
echo "## PBS stem:                    ${pbs_stem}"
echo "## Email for PBS notifications: ${email}"
echo "## PBS job memory required:     ${mem}"
echo "## PBS job NCPUS required:      ${ncpus}"
echo "## PBS job walltime required:   ${walltime}"
echo
echo "## Outputs created:"
echo
echo "## Output files saved to:       ${outpath_GRADE2021_Trimmomatic}"
echo "## This is logfile:             ${logfile}"

set -v

#................................................
#  Create PBS files
#................................................

## Write PBS header
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fww "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#!/bin/sh" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "##########################################################################" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Script:  ${pbs_stem}_${stem}_${thislogdate}.pbs" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Author:  Isabela Almeida" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Created: ${human_thislogdate} at QIMR Berghofer (Brisbane, Australia) - VSC" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Updated: ${human_thislogdate} at QIMR Berghofer (Brisbane, Australia) - VSC" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Version: v01" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Email:   ${email}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "##########################################################################" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done

## Write PBS directives
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#PBS -N ${pbs_stem}_${stem}_${thislogdate}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#PBS -r n" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#PBS -l mem=${mem}GB,walltime=${walltime},ncpus=${ncpus}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#PBS -m ae" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#PBS -M ${email}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done

## Write directory setting
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#................................................" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Set main working directory" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#................................................" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "## Change to main directory" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo 'cd ${PBS_O_WORKDIR}' >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo 'echo ; echo "WARNING: The main directory for this run was set to ${PBS_O_WORKDIR}"; echo ' >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done

## Write load modules
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#................................................" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Load Softwares, Libraries and Modules" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#................................................" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "module load ${module_trimmomatic}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
if [[ "$test" == true ]]; then cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "module load ${module_jobperf}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done; fi
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done

## Write PBS command lines
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#................................................" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#  Run step" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "#................................................" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
if [[ "$test" == true ]]; then cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "jobperf -record -w -rate 5s -http-disable-auth -http &" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done; fi
if [[ "$test" == true ]]; then cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "set -x" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done; fi
if [[ "$test" == true ]]; then cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "date >&2" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done; fi
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo 'echo "## Run gzip if flag yes at" ; date ; echo' >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; flag_merge=`grep -Fw "${path_file}" ${input} | cut -f4 | sort | uniq`; if [[ $flag_merge = "yes" ]]; then mergeF1=`grep -Fw "${path_file}" ${input} | cut -f2 | head -n1`; echo "zcat -c ${mergeF1} | gzip -c >> ${outpath_GRADE2021_Trimmomatic}/${stem}_R1.fastq.gz" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; elif [[ $flag_merge = "no" ]]; then echo "#Flag to do not merge file" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; elif [[ $flag_merge = "single" ]]; then echo "#Single reads flagged; not merging file" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; else echo "Unknown flag provided. Please provide either yes, no or single string and try again" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; fi; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; flag_merge=`grep -Fw "${path_file}" ${input} | cut -f4 | sort | uniq`; if [[ $flag_merge = "yes" ]]; then mergeF2=`grep -Fw "${path_file}" ${input} | cut -f2 | tail -n1`; echo "zcat -c ${mergeF2} | gzip -c >> ${outpath_GRADE2021_Trimmomatic}/${stem}_R2.fastq.gz" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; elif [[ $flag_merge = "no" ]]; then echo "#Flag to do not merge file" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; elif [[ $flag_merge = "single" ]]; then echo "#Single reads flagged; not merging file" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; else echo "Unknown flag provided. Please provide either yes, no or single string and try again" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; fi; done
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done

cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo 'echo "## Run Trimmomatic PE at" ; date ; echo' >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done
if [[ "$test" == true ]]; then cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "date >&2" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done; fi

cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'`; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; flag_merge=`grep -Fw "${path_file}" ${input} | cut -f4 | sort | uniq`; adapters_fasta=`grep -Fw "${path_file}" ${input} | cut -f3 | sort | uniq`; readlen=`grep -Fw "${path_file}" ${input} | cut -f6 | sort -n | tail -n1`; minlen=`get_minlen "${readlen}"`; steps_pe="ILLUMINACLIP:${adapters_fasta}:2:30:10:2:true LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:${minlen}"; steps_se="ILLUMINACLIP:${adapters_fasta}:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:${minlen}"; if [[ $flag_merge = "yes" ]]; then f1="${outpath_GRADE2021_Trimmomatic}/${stem}_R1.fastq.gz"; f2="${outpath_GRADE2021_Trimmomatic}/${stem}_R2.fastq.gz"; elif [[ $flag_merge = "no" ]]; then f1=`grep -Fw "${path_file}" ${input} | cut -f2 | head -n1`; f2=`grep -Fw "${path_file}" ${input} | cut -f2 | tail -n1`; fi; if [[ $flag_merge = "yes" || $flag_merge = "no" ]]; then echo "trimmomatic PE -phred33 -threads ${ncpus} ${f1} ${f2} ${outpath_GRADE2021_Trimmomatic}/adapter-trimmed_${stem}_R1.fq.gz ${outpath_GRADE2021_Trimmomatic}/unpaired_adapter-trimmed_${stem}_R1.fq.gz ${outpath_GRADE2021_Trimmomatic}/adapter-trimmed_${stem}_R2.fq.gz ${outpath_GRADE2021_Trimmomatic}/unpaired_adapter-trimmed_${stem}_R2.fq.gz ${steps_pe}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; elif [[ $flag_merge = "single" ]]; then f1=`grep -Fw "${path_file}" ${input} | cut -f2 | head -n1`; echo "trimmomatic SE -phred33 -threads ${ncpus} ${f1} ${outpath_GRADE2021_Trimmomatic}/adapter-trimmed_${stem}_R1.fq.gz ${steps_se}" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; fi; done

if [[ "$test" == true ]]; then cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "date >&2" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done; fi
cut -f1 ${input} | sort | uniq | while read path_file; do file=`echo "$(basename "${path_file%%.*}" | sed 's/\(.*\)\..*/\1/')" | sed 's/\*//g'` ; stem=`grep -Fw "${path_file}" ${input} | cut -f5 | sort | uniq`; echo "rm -f ${outpath_GRADE2021_Trimmomatic}/unpaired_adapter-trimmed_${stem}_R*.fq.gz" >> ${pbs_stem}_${stem}_${thislogdate}.pbs; done

#................................................
#  Submit PBS jobs
#................................................

## Submit PBS jobs 
ls ${pbs_stem}_*${thislogdate}.pbs | while read pbs; do echo ; echo "#................................................" ; echo "# This is PBS: ${pbs}" ;  echo "#" ; echo "# main command line(s): $(tail -n3 ${pbs} | head -n1)" ; echo "#" ; echo "# now submitting PBS" ; echo "qsub ${pbs}" ; qsub ${pbs} ; echo "#................................................" ; done

date ## Status of all user jobs (including HYDRA step 021 jobs) at
qstat -u "$user"

# This will remove $VARNAMES from output file with the actual $VARVALUE
# allowing for easily retracing commands
sed -i 's,${input},'"${input}"',g' "$logfile"
sed -i 's,${pbs_stem},'"${pbs_stem}"',g' "$logfile"
sed -i 's,${email},'"${email}"',g' "$logfile"
sed -i 's,${mem},'"${mem}"',g' "$logfile"
sed -i 's,${ncpus},'"${ncpus}"',g' "$logfile"
sed -i 's,${walltime},'"${walltime}"',g' "$logfile"
sed -i 's,${human_thislogdate},'"${human_thislogdate}"',g' "$logfile"
sed -i 's,${thislogdate},'"${thislogdate}"',g' "$logfile"
sed -i 's,${user},'"${user}"',g' "$logfile"
sed -i 's,${module_trimmomatic},'"${module_trimmomatic}"',g' "$logfile"
sed -i 's,${module_jobperf},'"${module_jobperf}"',g' "$logfile"
sed -i 's,${adapters_fasta},'"${adapters_fasta}"',g' "$logfile"
sed -i 's,${outpath_GRADE2021_Trimmomatic},'"${outpath_GRADE2021_Trimmomatic}"',g' "$logfile"
sed -i 's,${logfile},'"${logfile}"',g' "$logfile"
sed -n -e :a -e '1,3!{P;N;D;};N;ba' $logfile > tmp ; mv tmp $logfile
set +v