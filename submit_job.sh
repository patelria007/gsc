#!/bin/bash
#SBATCH --job-name=gsc_orbit
#SBATCH --output=jobs/orbit_%j.out
#SBATCH --error=jobs/orbit_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --partition=siena

# Change according to node configuration
WORKERS=12

# Locate code and set up environment
HOME=/home/rpatel38
cd $HOME/gsc
source .venv/bin/activate

# Ensure output directories exist before execution
mkdir -p results/logs
mkdir -p jobs

python main.py --mode parallel --workers $WORKERS

