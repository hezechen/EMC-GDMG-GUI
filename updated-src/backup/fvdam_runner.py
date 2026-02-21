# app/grass_mass_binary/src/fvdam_runner.py

import random
import numpy as np
from .id import get_random_id
from .physics_lambda import generate_physics_lambda
from .ring_placer import RingPlacer
from .run_job import run_job

def fine_sampling_function(x):
    return x**2

def run_demo(percentage: int, sub_job_id: int = 0):
    """
    Runs the FVDAM demo simulation with given standard deviation percentage and job ID offset.

    Args:
        percentage (int): Relative std deviation as a percentage.
        sub_job_id (int): Index to select mean radius.

    Returns:
        dict: Output info, or None if simulation failed after retries.
    """
    #min_radius = 10
    #max_radius = 100
    #num_values = 100

    #valid_mean_radii = min_radius + (max_radius - min_radius) * fine_sampling_function(np.arange(0, 1, 1 / num_values))
    mean_r = 13 #10.9 #valid_mean_radii[sub_job_id % len(valid_mean_radii)]#mean radius
    std_r = mean_r * percentage / 100 #standard deviation
    print(mean_r)
    gen_lam = generate_physics_lambda(1, 0.1, 0.1, 0, 0)
    out_r = lambda: random.gauss(mean_r, std_r)

    max_trials = 20
    for _ in range(max_trials):
        job_id = get_random_id()
        ring_placer = RingPlacer(200, 200)#width and height
        ring_placer.ring_inner_lambda = lambda n: 0
        ring_placer.ring_outer_lambda = lambda n, in_r: out_r()
        ring_placer.ring_placement_lambda = gen_lam

        job_output = run_job(job_id, ring_placer, 60, [2], wrapped=False)#num of ring
        if job_output:
            return {
                "job_id": job_id,
                "mean_radius": float(mean_r),
                "std_dev_radius": float(std_r),
                "status": "success",
                "output": str(job_output)
            }

    return {
        "status": "failed",
        "message": "Simulation failed after max attempts."
    }

if __name__ == "__main__":
    print("Start generating:")
    run_demo(25,10)
