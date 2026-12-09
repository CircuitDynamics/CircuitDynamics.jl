using TikzPictures

const PREAMBLE = raw"""
\usepackage{tikz}
\usetikzlibrary{positioning,arrows.meta,fit,backgrounds,calc,decorations.pathreplacing}
\definecolor{authc}{HTML}{DCE9F7}
\definecolor{irc}{HTML}{FCE9C8}
\definecolor{solvc}{HTML}{DDF0DB}
\definecolor{extc}{HTML}{EDE3F4}
\tikzset{
  box/.style={draw, rounded corners=2pt, minimum height=7mm, align=center, font=\small, inner sep=3pt},
  auth/.style={box, fill=authc},
  ir/.style={box, fill=irc},
  solv/.style={box, fill=solvc, minimum width=19mm},
  ext/.style={box, fill=extc},
  flow/.style={-{Stealth[length=2mm]}, thick},
  lbl/.style={font=\footnotesize\itshape, text=black!65},
}
"""

const PIPELINE = raw"""
\node[auth] (spice) {SPICE deck};
\node[auth, below=3mm of spice] (jl) {Julia netlist};
\node[auth, below=3mm of jl] (meta) {Meta-components\\(hierarchy)};
\node[auth, below=3mm of meta] (def) {\texttt{ModelDefinition}\\\texttt{@device}, catalog};
\node[ir, right=14mm of jl] (nl) {Netlist IR};
\node[auth, right=14mm of def] (inst) {\texttt{ModelInstance}};
\node[ir, right=14mm of $(nl)!0.5!(inst)$] (asm) {\texttt{ModelAssembly}\\[-1pt]\scriptsize elaboration: names, parameters,\\[-2pt]\scriptsize hierarchy, MNA unknowns, validation};
\node[ir, right=14mm of asm] (low) {Numerical lowering\\[-1pt]\scriptsize stamps, Jacobians};
\node[ir, right=14mm of low, thick] (ir) {Compiled circuit (IR)\\[-1pt]\scriptsize $\frac{d\,q(x)}{dt}+f(x)=b(t)$\\[-2pt]\scriptsize $\partial q/\partial x,\ \partial f/\partial x$, metadata};
\draw[flow] (spice.east) -| (nl.north); \draw[flow] (jl) -- (nl); \draw[flow] (meta.east) -| (nl.south);
\draw[flow] (def) -- (inst);
\draw[flow] (nl.east) -| (asm.north); \draw[flow] (inst.east) -| (asm.south);
\draw[flow] (asm) -- (low); \draw[flow] (low) -- (ir);
\node[solv, right=18mm of ir, yshift=18mm] (dc) {DC};
\node[solv, below=2.5mm of dc] (ac) {AC};
\node[solv, below=2.5mm of ac] (td) {Transient};
\node[solv, below=2.5mm of td] (hb) {Harmonic\\balance};
\node[solv, below=2.5mm of hb] (nz) {Noise,\\reduction};
\foreach \s in {dc,ac,td,hb,nz} {\draw[flow] (ir.east) -- ++(9mm,0) |- (\s.west);}
\node[lbl, above=2mm of spice] {authoring};
\node[lbl, above=11mm of asm] {assembly and lowering};
\node[lbl, above=2mm of dc] {solvers};
"""

const SOLVERS = raw"""
\node[ir, minimum width=62mm] (ir) {Compiled circuit: $\frac{d\,q(x)}{dt}+f(x)=b(t)$};
\node[solv, below left=18mm and -1mm of ir, minimum width=34mm, minimum height=15mm] (dc) {\textbf{DC}\\[-1pt]\scriptsize $f(x_0)=b_0$\\[-2pt]\scriptsize Newton, homotopy};
\node[solv, right=3mm of dc, minimum width=34mm, minimum height=15mm] (ac) {\textbf{AC}\\[-1pt]\scriptsize $[J_f+j\omega J_q]\,\delta x=\delta b$};
\node[solv, right=3mm of ac, minimum width=34mm, minimum height=15mm] (td) {\textbf{Transient}\\[-1pt]\scriptsize implicit stepping on $q$\\[-2pt]\scriptsize TR, BE, BDF2, TR-BDF2};
\node[solv, right=3mm of td, minimum width=34mm, minimum height=15mm] (hb) {\textbf{Harmonic balance}\\[-1pt]\scriptsize Fourier derivative of $q$\\[-2pt]\scriptsize plus $f$; GMRES / KLU};
\foreach \s in {dc,ac,td,hb} {\draw[flow] (ir.south) -- ++(0,-6mm) -| (\s.north);}
\node[ext, below=16mm of $(ac)!0.5!(td)$, minimum width=50mm] (la) {KLU, LAPACK, Krylov};
\foreach \s/\dx in {dc/-18mm, ac/-6mm, td/6mm, hb/18mm} {\draw[flow, dashed] (\s.south) -- ++(0,-6mm) -| ([xshift=\dx]la.north);}
"""

const ECOSYSTEM = raw"""
\node[ir, minimum width=48mm, minimum height=14mm] (core) {\textbf{CircuitDynamics.jl}\\[-1pt]\scriptsize models, IR, solvers, RF networks};
\node[ext, left=16mm of core, minimum height=12mm] (sch) {\textbf{NetlistSchematics.jl}\\[-1pt]\scriptsize netlist $\to$ SVG, no dependencies};
\node[ext, right=16mm of core, minimum height=12mm] (gpu) {\textbf{CircuitDynamicsGPU.jl}\\[-1pt]\scriptsize Metal / CUDA / CPU execution};
\node[auth, above=9mm of core] (in) {SPICE decks, Julia netlists, models};
\draw[flow] (in) -- (core);
\draw[flow, dashed] (in.west) -| (sch.north);
\draw[flow, dashed] (in.east) -| (gpu.north);
\node[lbl, below=2mm of sch] {separate package};
\node[lbl, below=2mm of gpu] {separate package};
\node[ext, below=12mm of core, minimum height=12mm] (pec) {\textbf{PortEmbedCertificates.jl}\\[-1pt]\scriptsize certified error bounds for S-parameter transients};
\node[auth, left=12mm of pec] (vna) {VNA data, error bounds,\\[-1pt]physical assumptions};
\draw[flow, dashed] (core) -- node[lbl, right] {fit, nominal transient} (pec);
\draw[flow] (vna) -- (pec);
\node[lbl, right=3mm of pec] {separate package};
"""

const LADDER_PREAMBLE = PREAMBLE * raw"""
\usepackage[american,siunitx]{circuitikz}
"""

const LADDER = raw"""
\draw (0,0) to[sinusoidal voltage source, l=$V_1$] (0,-2) node[ground]{};
\draw (0,0) to[R, l=$R_S$\,50\,$\Omega$] (2.2,0) coordinate(n0);
\draw (n0) to[L, l=$L$\,100\,nH] (4.8,0) coordinate(n1);
\draw (n1) to[C, l=$C$\,40\,pF] ++(0,-2) node[ground]{};
\draw (n1) to[L, l=$L$] (7.4,0) coordinate(n2);
\draw (n2) to[C, l=$C$] ++(0,-2) node[ground]{};
\draw (n2) -- (8.4,0);
\node at (9.1,0) {$\cdots$};
\draw (9.8,0) -- (10.4,0) to[L, l=$L$] (13,0) coordinate(nN);
\draw (nN) to[C, l=$C$] ++(0,-2) node[ground]{};
\draw (nN) to[short, -*] ++(1.2,0) coordinate(out) to[R, l=$R_L$\,50\,$\Omega$, *-] ++(0,-2) node[ground]{};
\draw[decorate, decoration={brace, amplitude=6pt, mirror}] (4.0,-2.7) -- (13.4,-2.7) node[midway, below=7pt] {$N$ identical sections ($N=10,\,100,\,1000$)};
\node[above] at (out) {$V_\mathrm{out}$};
"""

const OUT = joinpath(@__DIR__, "..", "src", "assets")
mkpath(OUT)
for (name, body) in ("pipeline" => PIPELINE, "solvers" => SOLVERS, "ecosystem" => ECOSYSTEM, "ladder" => LADDER)
    tp = TikzPicture(body; options="", preamble=name == "ladder" ? LADDER_PREAMBLE : PREAMBLE)
    path = joinpath(OUT, name)
    save(SVG(path), tp)
    # opaque white background so the figure stays readable on dark themes
    svg = read(path * ".svg", String)
    svg = replace(svg, r"(<svg[^>]*>)" => s"\1\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>"; count=1)
    write(path * ".svg", svg)
    println("wrote ", name, ".svg")
end
