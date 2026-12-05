from evalsquid import khapaev as kh
# from networkx import radius
import numpy as np
from pathlib import Path
script_dir = Path(__file__).resolve().parent

if __name__ == "__main__":
    variable_list = [7.7]
    layers = 11
    thicknesses = [0.05]
    for variable in variable_list:
        for thickness in thicknesses:

            scale_bar = 106
            factor = 101/scale_bar * 1e-3
            polygon = kh.combine_coords(script_dir/f"geometry", search_string="0*.txt", delimiter=",") * factor
            # flip y-axis
            polygon[:,1] *= -1

            radius = variable*factor
            hole_location = np.array([-0.9, -2]) * factor
            squid_hole = np.array([hole_location, [radius, 1]])

            ells_list = []
            for n in range(layers):
                squid_hole_ells = kh.create_ell_hole(n, center=squid_hole[0],
                                                    radius=squid_hole[1][0],
                                                    hole_id=n+1,
                                                    clockwise=True)
                poly_ells = kh.create_ell_command(polygon, k=n)
                ells = kh.combine_ells(squid_hole_ells, poly_ells)
                ells_list.append(ells)

            ells = kh.combine_ells(*ells_list)

            ah = 0.0025
            # lmbds = [*np.linspace(.07,.09, 5), *np.linspace(.095, .115, 11), *np.linspace(.12, .14, 5)]#[0.1077]
            lmbd=0.112

            name = f"H30_detailed_tip_{layers}_t_{thickness}_ah_{ah}_lmbd_{lmbd}_rad_{radius}_sb_{scale_bar}.txt"
            kh.create_config_file(script_dir/"configs3"/name,
                                nc = layers,
                                cond=[[n, -thickness, .0] for n in range(layers)],
                                hc=[[n+1, 1/layers] for n in range(layers)],
                                lmbd=lmbd,
                                pb=3,
                                ah=ah,
                                # grds=1e-3,
                                ahb=ah,
                                bn=0,
                                avg="off",
                                ms={n: np.linspace(0,1,layers,endpoint=True)[n] if layers != 1 else 0.5 for n in range(layers)},
                                pointinpatch=[[n, 0, squid_hole[0][0], -squid_hole[1][0]*2] for n in range(layers)],
                                pointinhole=[[n, n+1, *squid_hole[0]] for n in range(layers)],
                                ells=ells)
