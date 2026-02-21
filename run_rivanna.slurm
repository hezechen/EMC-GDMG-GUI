#!/bin/bash

#SBATCH --ntasks=1
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --account=chengroup
#SBATCH --partition=standard

module purge
module load miniforge/24.3.0-py3.11
module load matlab
python -m pip install -r requirements.txt
python src/main.py 5 ${SLURM_ARRAY_TASK_ID}