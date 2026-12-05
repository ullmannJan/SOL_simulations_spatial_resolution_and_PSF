from pathlib import Path
script_dir = Path(__file__).parent.resolve()
from evalsquid.khapaev.khapaev_matlab import create_3cjj_squid_config


(script_dir/"configs").mkdir(parents=True, exist_ok=True)

for diameter_um in [0.005, 0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.4]:
    create_3cjj_squid_config(script_dir/f"configs/sol_red_dsq={diameter_um}um_layers=11.txt",
                            layers=11,
                            squid_diameter_um=diameter_um,
                            reduced_terminals=True
                            )
    