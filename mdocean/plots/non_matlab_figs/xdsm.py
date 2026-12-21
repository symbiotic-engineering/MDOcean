import os

import pyxdsm.XDSM
from pyxdsm.XDSM import XDSM, OPT, SOLVER, FUNC, LEFT

# Change `use_sfmath` to False to use computer modern
x = XDSM(use_sfmath=True, optional_latex_packages=["CharisSIL"])

x.add_system("opt", OPT, r"\text{Optimizer}")
x.add_system("geom", FUNC, r"\text{Geometry}")
x.add_system("hydro", FUNC, r"\text{Hydrodynamics}")
x.add_system("solver", SOLVER, r"\text{Iteration}")
x.add_system("dynam", FUNC, (r"\text{Dynamics}", r"\text{and Control}"))
x.add_system("struct", FUNC, r"\text{Structures}")
x.add_system("econ", FUNC, r"\text{Economics}")
x.add_system("F", FUNC, r"\text{Objective}")
x.add_system("G", FUNC, r"\text{Constraints}")

x.connect("opt", "geom", (r"\text{Dimensions,}",r"\text{Thicknesses}"))
x.connect("opt", "hydro", r"\text{Dimensions}")
x.connect("opt", "dynam", (r"\text{Generator}",r"\text{ratings}"))
x.connect("opt", "struct", (r"\text{Dimensions,}", r"\text{thicknesses}"))
x.connect("opt", "econ", (r"\text{Generator}",r"\text{ratings}"))

x.connect("solver","dynam", (r"\text{Dynamic}",r"\text{response guess}"))
x.connect("dynam","solver", (r"\text{Dynamic}",r"\text{response residual}"))

x.connect("geom", "dynam", r"\text{Mass}")
x.connect("geom", "econ", r"\text{Material volume}")
x.connect("hydro", "dynam", (r"\text{Hydrodynamic}",r"\text{coefficients}"))
x.connect("dynam", "struct", r"\text{Loads}")
x.connect("dynam", "econ", r"\text{Power}")

x.connect("geom", "G", (r"\text{Stability and}",r"\text{hydrostatic constraints}"))
x.connect("dynam", "G", r"\text{Amplitude constraints}")
x.connect("struct", "G", r"\text{Structural constraints}")

x.connect("dynam","F", r"\text{Power}")
x.connect("econ","F", (r"\text{LCOE,}",r"\text{Capital cost}"))

x.connect("F", "opt", "J")
x.connect("G", "opt", "g")

x.add_output("opt", "x^*", side=LEFT)
x.add_output("F", "J^*", side=LEFT)
x.add_output("G", "g^*", side=LEFT)
outdir = "mdocean/plots/non_matlab_figs"
x.write("xdsm", outdir=outdir, build=False)

# pyXDSM hardcodes an absolute path to its installed diagram_styles.tex, which
# breaks compiling on any other machine or in the tex Docker environment.
# Point at the vendored copy next to xdsm.tikz instead.
tikz_path = os.path.join(outdir, "xdsm.tikz")
styles_path = os.path.join(os.path.dirname(pyxdsm.XDSM.__file__), "diagram_styles").replace("\\", "/")
with open(tikz_path) as f:
    tikz = f.read()
with open(tikz_path, "w") as f:
    f.write(tikz.replace(styles_path, "diagram_styles"))
