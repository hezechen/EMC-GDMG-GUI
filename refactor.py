import os
import re
import shutil
import numpy as np


def pass_to_file(directory, percent, num_rings):
    if not os.path.isdir(f'numbered_jobs\\{percent}'):
        os.mkdir(f'numbered_jobs\\{percent}')
    
    if not os.path.isdir(f'numbered_jobs\\{percent}\\{num_rings}'):
        os.mkdir(f'numbered_jobs\\{percent}\\{num_rings}')
    
    job_name = directory.split('\\')[-1]
    new_directory = f'numbered_jobs\\{percent}\\{num_rings}\\{job_name}'
    
    print(directory, new_directory)
    os.rename(directory, new_directory)

percentages = np.arange(5,41,5)
fiber_nums = np.arange(5,41, 5)


for percent in percentages:
    for num in fiber_nums:
        directory = f'percentage_jobs\\{percent}'
        jobs = [x[0] for x in os.walk(directory)][1:]

        for job in jobs:
            try:
                with open(f'{job}\\anl_out.txt', 'r') as file:
                    text = file.read()
                num_rings = int(
                    re.search(r'Interior Rings Count: (\d+)', text).groups()[0]
                )
                print(num_rings)
                if num_rings % 5 == 0 and num_rings <= 50:
                    pass_to_file(job, percent, num_rings)
                else:
                    shutil.rmtree(job)
            except Exception as e:
                print(e)