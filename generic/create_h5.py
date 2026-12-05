import evalsquid.spatial_resolution as sr
import evalsquid.khapaev as kh
import glob
import h5py
from pathlib import Path
script_dir = Path(__file__).parent.resolve()

if __name__ == '__main__':
    
    data_dir = script_dir/"results"
    data_dir.mkdir(exist_ok=True)
    for directory in (script_dir/"configs/results").glob("*"):
        if not directory.is_dir():
            continue
        khapaev_simulation_files_path = directory
        subfix = directory.name

        h5_folder_path = data_dir/f"h5_{subfix}"
        h5_folder_path.mkdir(exist_ok=True)
        
        angles = [0, 10]
        
        setup_file = list(khapaev_simulation_files_path.glob("*.txt"))[0]
        setup = kh.load_setup_file(setup_file)
        
        for angle in angles:
            h5_file_path = h5_folder_path/f"{setup_file.stem}_{angle}°_{subfix}.h5"
        
            with h5py.File(h5_file_path, "w") as h5_file:
                
                h5_file.attrs.update(dict(setup=setup["file_content"]))
                
                for f in glob.glob(str(directory/rf"calcH_{subfix}/*_{angle}°_*.hpt.dat")):
                    print(Path(f).name)
                    
                    sr.simulation_file_to_h5(h5_file=h5_file, file_path=f)
            




