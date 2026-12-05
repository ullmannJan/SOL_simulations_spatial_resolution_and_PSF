import khapaev_runner as kr
from pathlib import Path
script_dir = Path(__file__).parent.resolve()

kr.setup.khapaev_path = r"C:\Users\ullmann\Jan\Programs\3D-MLSI"
kr.setup.khapaev_path = r"D:\rk\JanUllmann\3D-MLSI"
kr.setup.khapaev_extension = ".txt"
kr.setup.log_results = False
kr.setup.num_workers = 2
kr.run(script_dir/"configs3")
