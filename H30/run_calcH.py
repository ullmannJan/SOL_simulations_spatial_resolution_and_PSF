from evalsquid import khapaev as kh
from evalsquid import spatial_resolution as sr
import khapaev_runner as kr
import numpy as np
from pathlib import Path
from itertools import product
import time

script_dir = Path(__file__).parent.resolve()

if __name__ == "__main__":

    kr.setup.khapaev_path = r"D:\rk\JanUllmann\3D-MLSI"
    kr.setup.khapaev_path = r"C:\Users\ullmann\Jan\Programs\3D-MLSI"
    kr.setup.khapaev_extension = ".txt"
    kr.setup.log_results = False
    kr.setup.num_workers = 15

    distances = np.linspace(0.01, 0.4, 79) + 0.0025
    angles = [10]

    # folders where the simulated data lies, only the calcH.exe is calculated now
    dir = script_dir
    for dir in (script_dir/"../configs/results").glob("*"):
        if not dir.is_dir():
            continue
        # if "_21_t" not in dir.name and "_31_t" not in dir.name:
        #     continue
        if "11_t_0.05_ah_0.0025" not in dir.name:
            continue
        print(f"Processing directory: {dir.name}")

        khapaev_simulation_files_path = dir
        # subfix = "high_res"
        subfix = script_dir.name + "_2.5nm_shift"

        # calculate magnetic field
        processes = []
        running_processes = []

        for angle, distance in product(angles, distances):

            setup_file_name = list(khapaev_simulation_files_path.glob("*.txt"))[0]
            # load setup file to get the tip hole distance and cantilever thickness
            setup = kh.load_setup_file(setup_file_name)
            ps, holes = kh.extract_structure(setup['ell'])
            tip_hole_distance = np.array(ps[0])[:,1].max() * 1e-6
            cantilever_thickness = (setup["cond"][0, 2] - setup["cond"][0, 1]) * 1e-6

            size = 0.75
            file_name = sr.tilted_cantilever(angle = np.deg2rad(angle),
                                                g_steps = (-size, size, 600),
                                                h_steps = (-size, size, 600),
                                                distance = distance,
                                                file_path = dir/f"calcH_{subfix}",
                                                file_prefix = dir.parent.name)
            add_info = {
                "distance squid plane [m]": distance * 1e-6,
                "distance tip plane [m]": distance * 1e-6 - np.sin(np.deg2rad(angle)) * tip_hole_distance,
            }
            sr.save_meta_data(file_name, angle, distance*1e-6, tip_hole_distance, cantilever_thickness, other=add_info)

            # wait for the processes to finish
            while len(running_processes) >= kr.setup.num_workers:
                for p in running_processes:
                    if p.poll() is not None:
                        running_processes.remove(p)
                time.sleep(15)

            # run calculation
            p, _, _ = kr.runner.calculate_H_field(dir, str(setup_file_name)[:-4], "-Hpt", file_name)
            # print(f"Started process {p.pid}")
            processes.append(p)
            running_processes.append(p)

            print(angle, distance)

        exit_codes = [p.wait() for p in processes]
