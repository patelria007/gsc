#!/bin/bash
#SBATCH --job-name=gsc_orbit
#SBATCH --output=jobs/orbit_%j.out
#SBATCH --error=jobs/orbit_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=6:00:00
#SBATCH --partition=turin128

HOME=/home/rpatel38
cd $HOME/gsc

source .venv/bin/activate

# Load your specific environment (adjust for your Nix or Singularity setup)
module load python/3.13

# Ensure output directories exist before execution
mkdir -p results/logs
mkdir -p jobs

# Node c28 has 128 cores and 768GB+ RAM. 
# Request whole node, but spawn 24 workers as memory buffer.
python main.py --mode parallel --workers 24

