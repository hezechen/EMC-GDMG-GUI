import random
import math
from .id import get_random_id
from .physics_lambda import generate_physics_lambda
from .ring_placer import RingPlacer
from .run_job import run_job

def run_demo(fiber_volume_fraction: float, num_fibers: int, rel_std_dev: float):
    area = 200 * 200
    mu0 = math.sqrt(fiber_volume_fraction * area / (math.pi * num_fibers))
    sigma0 = mu0 * rel_std_dev
    out_r = lambda: random.gauss(mu0, sigma0)

    expected_spacing = math.sqrt(area / num_fibers)
    direct_grm = expected_spacing / mu0
    adjusted_grm = max(0.5, min(5, direct_grm / 1.8))
    gen_lam = generate_physics_lambda(adjusted_grm, 0.1, 0.1, 0, 0)

    job_id = get_random_id()
    ring_placer = RingPlacer(200, 200)
    ring_placer.ring_inner_lambda     = lambda n: 0
    ring_placer.ring_outer_lambda     = lambda n, in_r: out_r()
    ring_placer.ring_placement_lambda = gen_lam

    orig_generate = ring_placer.generate_rings
    def generate_exact(n: int):
        max_attempts = 100
        for attempt in range(max_attempts):
            orig_generate(n)
            if len(ring_placer.ring_list) == n:
                return
        raise RuntimeError(f"Only placed {len(ring_placer.ring_list)}/{n} fibers after {max_attempts} attempts")
    ring_placer.generate_rings = generate_exact

    return run_job(
        job_id,
        ring_placer,
        num_fibers,
        fiber_volume_fraction,
        [2],
        wrapped=False,
    )

if __name__ == "__main__":
    print(run_demo(0.3, 3, 0))