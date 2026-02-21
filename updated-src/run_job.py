import math
import time
from .matlab_connector import get_matlab_analysis
from .ring_placer import RingPlacer
import matplotlib.pyplot as plt
import os

curr_time = 0
def establish_time():
    global curr_time
    curr_time = time.time()

def get_time_diff():
    now = time.time()
    global curr_time
    diff = now - curr_time
    curr_time = now
    return diff

def linspace(start: float, stop: float, n: int):
    return [start + i*(stop-start)/n for i in range(n+1)]

def polar_hist(data):
    dN = 10
    n_bin = [0 for _ in range(360//dN)]
    for value in data:
        b = int(value // dN)
        n_bin[b] += 1
    for i in range(len(n_bin)):
        n_bin[i] /= len(data)
    theta = list(map(math.radians, range(0,360,dN)))
    tick_label = range(0,360,dN)
    width = [math.radians(dN) for _ in range(360//dN)]
    colors = plt.cm.viridis(n_bin)
    ax = plt.subplot(projection='polar')
    ax.bar(theta, n_bin, bottom=0, color=colors, width=width, tick_label=tick_label)

def run_job(
    job_id: str,
    ring_placer: RingPlacer,
    num_rings: int,
    fiber_volume_fraction: float,
    lop_arr: list[int],
    wrapped: bool = False
):
    folder_name = './jobs/' + job_id + '/'
    start_time = time.time()
    establish_time()

    ring_placer.generate_rings(num_rings)
    placement_time = get_time_diff()

    sq_radius = sum(r.out_r**2 for r in ring_placer.get_interior_rings_unwrapped())
    scale_factor = math.sqrt(
        fiber_volume_fraction * ring_placer.width * ring_placer.height
        / (math.pi * sq_radius)
    )
    for ring in ring_placer.ring_list:
        ring.out_r *= scale_factor

    os.makedirs(folder_name, exist_ok=True)
    material_buffer = ring_placer.generate_material_matrix(1, 2, 3, wrapped=wrapped)
    volume_fraction = material_buffer.get_body_fraction()
    buffer_time = get_time_diff()

    correction = math.sqrt(fiber_volume_fraction / volume_fraction)
    if abs(correction - 1.0) > 1e-3:
        for ring in ring_placer.ring_list:
            ring.out_r *= correction
        material_buffer = ring_placer.generate_material_matrix(1, 2, 3, wrapped=wrapped)
        volume_fraction = material_buffer.get_body_fraction()

    material_buffer.save_image(folder_name + 'input.png', {1: 0, 2: (255,199,126)})

    average_neighbors = ring_placer.get_neighbor_distribution(3, wrapped=wrapped)
    plt.hist(average_neighbors, bins=range(0,10,1), density=True)
    plt.xticks(range(0,10,1))
    plt.title('Average Neighbors')
    plt.savefig(folder_name + 'neighbor_distribution.png')
    plt.clf()

    average_angle_neighbors = ring_placer.get_neighbor_angle_distribution(2.5, wrapped=wrapped)
    angle_rounded = list(map(round, average_angle_neighbors))
    plt.hist(angle_rounded, bins=range(0,360,30), density=True)
    plt.title('Average Angle Neighbors')
    plt.savefig(folder_name + 'angle_distribution.png')
    plt.clf()

    polar_hist(angle_rounded)
    plt.title('Average Angle Neighbors')
    plt.savefig(folder_name + 'angle_distr_polar.png')
    plt.clf()

    dist_average = ring_placer.get_neighbor_distance_average(2.5, wrapped=wrapped)
    plt.hist(dist_average, bins=linspace(0, max(dist_average), 10), density=True)
    plt.title('Average Neighbor Distance')
    plt.savefig(folder_name + 'neighbor_distance_avg.png')
    plt.clf()

    dist_spread = ring_placer.get_neighbor_distance_spread(2.5, wrapped=wrapped)
    plt.hist(dist_spread, bins=linspace(0, max(dist_spread), 10), density=True)
    plt.title('Spread Neighbor Distance')
    plt.savefig(folder_name + 'neighbor_distance_spread.png')
    plt.clf()

    anl_file = folder_name + 'anl_out.txt'
    with open(anl_file, 'w') as out_file:
        out_file.write(f'Placement Time: {placement_time}s\n')
        out_file.write(f'Buffer Time: {buffer_time}s\n')
        out_file.write(f'Volume Fraction: {volume_fraction}\n')
        out_file.write(f'Neighbors: {average_neighbors}\n')
        out_file.write(f'Angle Neighbors: {average_angle_neighbors}\n')
        out_file.write(f'Neighbor Distance Average: {dist_average}\n')
        out_file.write(f'Neighbor Distance Spread: {dist_spread}\n')

    establish_time()
    with open(anl_file, 'a') as out_file:
        for lop in lop_arr:
            get_matlab_analysis(material_buffer, folder_name, lop)
            new_time = get_time_diff()
            out_file.write(f'LOP {lop} Time: {new_time}s\n')
        end_time = time.time()
        out_file.write(f'Total Time: {end_time - start_time}s\n')

    return {
        "status": "success",
        "volume_fraction": volume_fraction,
        "placement_time": placement_time,
        "buffer_time": buffer_time
    }
