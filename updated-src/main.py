import random
import sys


import numpy as np
from id import get_random_id
from physics_lambda import generate_physics_lambda
from ring_placer import RingPlacer

from run_job import run_job

# 0 < x < 1   ->   0 < f(x) < 1
def fine_sampling_function(x):
   return x**2


min_radius = 10
max_radius = 100
num_values = 100

valid_mean_radii = min_radius + (max_radius-min_radius)*fine_sampling_function(np.arange(0, 1, 1/num_values))

percentage = int(sys.argv[1])
sub_job_id = int(sys.argv[2])

mean_r = valid_mean_radii[sub_job_id % len(valid_mean_radii)]

print(f'sigma = {percentage}, r = {mean_r}')
gen_lam = generate_physics_lambda(1,0.1,0.1,0,0)
std_r = mean_r * percentage / 100

out_r = lambda: random.gauss(mean_r,std_r)


maximum_trial_number = 20

for _ in range(maximum_trial_number):
   #Gets id for job
   job_id = get_random_id()

   #Establishes material buffer and ring placer
   ring_placer = RingPlacer(200,200)

   #Slightly variable inner radius
   ring_placer.ring_inner_lambda = lambda n: 0
   #Slightly variable outer radius
   ring_placer.ring_outer_lambda = lambda n,in_r: out_r()
   #Grid pattern placement with slight divergence
   ring_placer.ring_placement_lambda = gen_lam

   job_output = run_job(job_id,ring_placer, 300,[2,4,6], wrapped=False)
   if job_output:
      break