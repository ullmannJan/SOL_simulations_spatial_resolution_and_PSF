import evalsquid.spatial_resolution as sr
import evalsquid.khapaev as kh
import glob
import h5py
from pathlib import Path
script_dir = Path(__file__).parent.resolve()

if __name__ == '__main__':
    
    data_dir = script_dir
    for dir in (script_dir/"../configs").glob("*"):
        if not dir.is_dir():
            continue
        # if "_11_"  in dir.name:
        #     continue
        if "11_t_0.05_ah_0.0025" not in dir.name:
            continue
        khapaev_simulation_files_path = dir
        subfix = data_dir.name + "_2.5nm_shift"

        h5_folder_path = data_dir/f"h5_{subfix}"
        h5_folder_path.mkdir(exist_ok=True)
        
        angles = [10]
        
        setup_file = list(khapaev_simulation_files_path.glob("*.txt"))[0]
        setup = kh.load_setup_file(setup_file)
        
        for angle in angles:
            h5_file_path = h5_folder_path/f"{setup_file.stem}_{angle}°_{subfix}.h5"
        
            with h5py.File(h5_file_path, "w") as h5_file:
                
                h5_file.attrs.update(dict(setup=setup["file_content"]))
                
                for f in glob.glob(str(dir/rf"calcH_{subfix}/*_{angle}°_*.hpt.dat")):
                    print(Path(f).name)
                    
                    sr.simulation_file_to_h5(h5_file=h5_file, file_path=f)
            




