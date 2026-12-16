#let navy = rgb("#112f42")
#let wine = rgb("#a42046")
#let teal = rgb("#00746f")
#let gray = rgb("#405f6c")
#let mist = rgb("#edf4f4")
#let hair = rgb("#bfd0d4")
#let sans = "DejaVu Sans"
#set document(title: "Power flow and parity in staggered harmonic cylinders", author: "Matthew Scott Gibson", date: datetime(year: 2026, month: 12, day: 16, hour: 12, minute: 0, second: 0))
#set page(paper: "us-letter", margin: (x: .86in, top: .84in, bottom: .8in),
  header: [
    #set text(font: sans, weight: "bold", size: 8.2pt, fill: navy)
    CRIMSON OS #text(fill: wine)[∙] COMPUTATIONAL MECHANICS #h(1fr) #text(fill: gray)[PREPRINT   /   v1.0.0]
    #v(-4pt)
    #line(length:100%, stroke:.55pt + hair)
  ],
  footer: [
    #line(length:100%, stroke:.55pt + hair)
    #v(-4pt)
    #set text(font: sans, size:8pt, fill:gray)
    Gibson   /   Power flow and parity #h(1fr) 16 December 2026 #h(.25in) #text(fill: navy,weight: "bold")[#context counter(page).display("1 / 1",both:true)]
  ])
#set text(font:"Libertinus Serif",size:11.5pt,fill:navy,lang:"en")
#set par(justify:true,leading:.58em,spacing:.82em)
#set math.equation(numbering:none)
#show link: set text(fill:teal)
#let tag(x) = text(font:sans,size:8.3pt,tracking:.7pt,weight:"bold",fill:wine)[#x]
#let head(n,t) = {
  tag(n)
  v(5pt)
  block(above:0pt,below:14pt)[#set par(justify:false,leading:4pt)
  #text(font:sans,size:19pt,weight:"bold")[#t]]
}
#let sub(t) = block(above:13pt,below:5pt)[#text(font:sans,size:11.6pt,weight:"bold",fill:teal)[#t]]
#let fig(filename,num,cap) = block(above:12pt,below:12pt)[
  #align(center,image("figures/"+filename+".svg",width:if filename=="curvature" {94%} else {100%}))
  #v(4pt)
  #set text(size:9.75pt,fill:gray)
  #set par(leading:3pt,justify:false)
  #text(fill:wine,weight:"bold")[Figure #num. ] #cap]
#let band(body) = block(width:100%,inset:(x:12pt,y:9pt),fill:mist,stroke:(left:2.4pt+teal),above:12pt,below:12pt)[#body]
#let tab(w, ..cells) = block(above:10pt,below:11pt)[
  #set text(font:sans,size:9.1pt)
  #set par(leading:2pt,justify:false)
  #show table.cell.where(y:0):set text(fill:white,weight:"bold")
  #table(columns:w,align:(x,y)=>if x==0 { left+horizon } else { right+horizon },stroke:none,
    fill:(x,y)=>if y==0 {navy} else if calc.odd(y) {mist} else {rgb("#fafbfb")},inset:(x:7pt,y:5.3pt),..cells)]
#let cite(n)=super[#text(fill:teal,weight:"bold")[#n]]
#tag[RESEARCH ARTICLE   /   MECHANICAL NETWORKS]
#v(9pt)
#block(above:0pt,below:10pt)[
  #set par(justify:false,leading:6pt)
  #text(font:sans,weight:"bold",size:25pt)[Power flow and parity in\ staggered harmonic cylinders]]
#text(font:sans,size:11pt,weight:"bold")[Matthew Scott Gibson] #h(8pt) #text(font:sans,size:9.6pt,fill:gray)[Crimson OS   /   Independent research   /   #link("https://orcid.org/0009-0001-4167-201X")[ORCID 0009-0001-4167-201X]]
#v(6pt)
#sub[Abstract]
A ring of forces applied to one row of a staggered cylinder produces a striking concentration of damping loss at the closing contact. Does this indicate that the seam absorbs energy from the rest of the lattice? We track cycle-averaged work and spring currents on a scalar network. At the reference frequency, the two seam strands dissipate 4.699 times the per-strand average elsewhere while exporting a net 0.01853 units of power. Moving the mismatch in the drive moves the maximum in all 195 intact-cylinder comparisons. A point force distinguishes the current crossing the seam from motion arriving by the longer route. Separately, alternating axial springs produce an exact odd-shift contrast of $4 g a^2$ in a local third stiffness moment. An exploratory comparison with archived microtubule simulations shows that the ranking of two proxy currents reverses when the normalization changes. These results identify which observations depend on loading, connectivity and parameter choice.

#sub[1   The question behind the peak]
The geometry is motivated by staggered microtubule lattices. Structural maps show seams in both 12-3 and 13-3 architectures.#cite[1] We use a much simpler object in which every contact, drive and detector can be controlled. A seam here means the set of springs closing the last strand onto the first. Its label alone specifies no special material.

#fig("lattice",1)[Six rows of the unwrapped cylinder. Strand 0′ repeats strand 0. Teal springs close the lattice three rows higher. The red forces in A miss one another across that closure. Moving seven forces up three rows in B moves the mismatch to strands 6–7. The graph stays fixed.]

The distinction is operational. A detector can lose energy to damping because a force acts on it directly, because power flows into it, or both. Sections 4–5 trace the energy path and establish which properties survive removal of the drive.

#pagebreak()
#head[02   /   METHODS][A power balance for every detector]
#sub[2.1   Network and forcing]
Label a site $(p,z)$ with strand $p=0,...,P-1$ and row $z=0,...,Z-1$. Each mass is one. Axial springs from $z$ to $z+1$ have stiffness $1+(-1)^z a$, with $abs(a)<1$. Lateral springs have stiffness $g$. Closure springs join $(P-1,z)$ to $(0,z+s)$ with stiffness $r g$. Open ends omit links beyond the last row. Periodic controls take row indices modulo $Z$. The reference network uses
$ (P,Z,s)=(13,60,3), quad g=0.25, quad r=1, quad a=0, quad gamma=0.03. $
The weighted graph Laplacian $K$ sums $k_(i j)(x_i-x_j)$ at site $i$. With dimensionless units, identical viscous drag $gamma$ and real motion $op("Re")(u e^(-upright(i) omega t))$, the forced response satisfies
$ (K - omega^2 I -upright(i)  gamma omega I) u=f. $
Each coherent drive has one entry $1/sqrt(P)$ per strand at row $Z/2$. To put the mismatch after strand $d<P-1$, shift the forces on strands 0 through $d$ up by $s$ rows. The original drive has $d=P-1$. Independent random phases on the original sites give the average of the single-site powers because all cross terms vanish in expectation.

#sub[2.2   Signed current and local loss]
For a set of sites $A$, let $W_A$ be the power supplied by external forces and $D_A$ the power removed by drag. We use the forced-lattice current convention of Zhang, Ren and Li.#cite[2] The net change in stored spring energy over a cycle is zero. Positive $J_(i j)$ denotes flow from $i$ to $j$.
$ W_A = omega/2 op("Im") sum_(i in A) overline(f_i) u_i, quad D_A=(gamma omega^2)/2 sum_(i in A) abs(u_i)^2,
 quad J_(i j)=(omega k_(i j))/2 op("Im")(overline(u_i) u_j). $
Multiplying the equations by the conjugate displacement and taking imaginary parts gives the balance below. Internal currents cancel in pairs. An unforced detector must import exactly its damping loss.
#band[$ sum_(i in A, j in.not A) J_(i j) = W_A - D_A. $]
For two entire adjacent strands define $R_A=(D_A/2) slash ((D_"all"-D_A)/(P-2))$. This compares loss per strand to the mean outside the pair. A large value can arise if the rest of the cylinder responds weakly.

#sub[2.3   Frequency selection]
Each 300-point scan runs from 0.02 to $1.05 sqrt(lambda_"max"(K))$ on its own linear grid. Two reference frequencies come from earlier exploratory scans. Comparisons use direct solves at the same frequencies across cases. A nested 1,197-point grid and a bounded search between adjacent points check how sampling affects the reported extrema. These are deterministic comparisons, with frequencies chosen after inspecting the response.


#pagebreak()
#head[03   /   DRIVEN RESPONSE][The maximum moves with the forces]
At $omega_H=2.23824205$, the strongest relative loss in the original open cylinder occurs across the closing strands. The frequency lies just above its highest undamped eigenfrequency, 2.235437. The pair receives 0.0361413 directly from the drive and loses 0.0176065 to drag. Its two exterior boundaries carry the remaining *0.0185348 outward*. The current across the seam itself is internal to this pair and drops out of that balance.

#fig("peak",2)[Loss per strand as a percentage of total damping loss at the same frequency. Red marks the closing pair. Teal marks an ordinary contact. The dotted line is the equal-share level of 1/13. Only the force locations change between panels.]

#tab((1fr,auto,auto,auto),
  [Force pattern],[R on 12–0],[R on 6–7],[12–0 share],
  [All sites on row 30],[4.698595],[0.502277],[46.07%],
  [Sites 0–6 on row 33],[0.502276],[4.698625],[8.37%])
Moving the step to each of 13 positions, with $Z in {30,48,60,72,120}$ and $gamma in {0.015,0.03,0.06}$, put the largest adjacent-pair loss at the mismatch in all $13 times 5 times 3 = 195$ full-strength trials at $omega_H$. Those trials share a model and a frequency. They quantify sensitivity across this grid. They do not constitute independent biological replicates.

#sub[3.1   Controls for coherence and direct work]
With independent phases at row 30, the ratio of expected powers is 0.9999975. In a separate control, independent equal-variance sources act on all rows of the four strands flanking the two detector pairs. Neither detector receives direct work. At $omega_H$ the seam pair takes 10.542% of input and the opposite pair 10.787% in the open case. Periodic ends give 10.967% to each. For 13 strands, the two tied choices of opposite pair are averaged in power before division.

#sub[3.2   A ratio peak and an absolute maximum]
The refined maximum of $R$ is 4.70947 at 2.23974. The refined maximum of absolute pair loss is 0.09870 at 1.80539, where $R=0.9312$. This difference matters whenever the denominator depends on frequency. The widely separated maxima answer different questions.

#pagebreak()
#head[04   /   DIRECT CURRENT][Which path carries the power?]
Drive one site on strand 12 at row 30. Sum $J_(i j)$ over all existing closing bonds from strand 12 to strand 0, then divide by total input power. Call this signed fraction $F$. A separate motion measure $T$ divides the strand-loss ratio $D_0 slash D_12$ by $D_7 slash D_6$ from a matched launch on strand 6. The second measure responds to waves arriving along either route around the cylinder.

#fig("current",3)[The weak seam uses a quarter of the ordinary lateral stiffness. Panel A shows the signed fraction over the scan. Panel B compares two weak closures near the upper band edge. Markers come from direct solves at the shared reference frequency, independent of the plotting grids.]

#sub[4.1   Cutting the direct path]
The reference $omega_C=2.18853041$ minimizes $T$ on the coarse weak, shifted grid. With all closing springs removed, $F$ vanishes exactly. The response measure remains positive because the other twelve contacts still connect the detector to the source.

#tab((1fr,auto,auto,auto),
[Closing contact],[Shift s],[Factor r],[100 F at the reference],
[Intact],[3],[1.00],[35.900%],
[Weakened, aligned],[0],[0.25],[2.450%],
[Weakened, staggered],[3],[0.25],[0.850%],
[Removed],[3],[0.00],[0.000%])
For the weak shifted case $T=0.02150$ at $omega_C$, versus 0.01104 with the closure removed. At 0.229858 the same weak case has $T=1.143$ while $F=-0.2465$. A negative value means a net flow back across that cut. The total dissipation remains positive. At $omega_C$ the weak shifted $100F$ changes from −0.356% to 0.850% to 1.165% as drag rises from 0.015 to 0.030 to 0.060.

#sub[4.2   Source and receiver exchange]
The complex response matrix is symmetric under transposition. Point reciprocity follows. Exchanging a point source and an entire receiving strand changes the observable. At 0.74385, launching on row 30 from opposite sides gives ratios of 0.92694 and 0.71548 in the intact case. Reflecting the reverse launch to row $59 - 30 = 29$ restores 0.92694. This comparison supplies no evidence of a passive valve.

#pagebreak()
#head[05   /   GEOMETRY][Two consequences of staggered closure]
#sub[5.1   A local stiffness identity]
Set $r=1$ and $P>=5$. Use an even periodic length $Z>=6$ or open ends. Compare the bonded pair $(P-1,z),(0,z+s)$ with the ordinary pair $(b-1,z),(b,z)$, where $b=floor(P/2)$. For open ends, both $z$ and $z+s$ must be at least two rows from either end. All four sites then have their full complement of bonds. Let $Delta_j$ be the difference between the corresponding entries of $K^j$, closure first.
#band[$ Delta_1=Delta_2=0, quad Delta_3=cases(4 g a^2 & "for odd " s, 0 & "for even " s). $]
*Proof.* Locally $K=c I-W$ with weighted adjacency $W$ and $c=2+2g$. Each bonded off-diagonal entry is $-g$. The endpoints have no common neighbor, so the second entry in the sequence is $-2c g$ for either contact. In the cube, the diagonal and backtracking contributions also agree. Each endpoint has the same incident sum of squared weights, and the traversed lateral edge has the same weight.

Only the two length-three paths that go up or down one row, cross laterally and return remain to compare. For an ordinary or even-shift bond their combined weight in $W^3$ is $g[(1+a)^2+(1-a)^2]$. An odd shift exchanges the axial weights on the far side, giving $2g(1-a^2)$. Subtraction with the minus sign of $-W^3$ yields the claim. #h(1fr) $square$

This is a contact-resolved spectral moment, $(K^3)_(i j)=sum_n lambda_n^3 v_(i n) v_(j n)$ in an orthonormal eigenbasis. A sweep over 1,944 lattices and 56,160 matched contacts gave a maximum third-moment error of $1.42 times 10^(-14)$. The identity holds at multiple circumferences. Weakening the seam changes even the first moment.

#sub[5.2   A global phase condition]
Now impose axial periodicity and homogeneous springs ($a=0$, $r=1$). Let $S$ advance one strand, shifting by $s$ rows on wrapping, and let $A$ advance one row. Then $S^P=A^s$. For a common mode with phases $kappa$ and $q$ this screw condition gives#cite[3]
$ q=2 pi n/Z, quad kappa=(2 pi m+s q)/P, quad T_P(cos kappa)=cos(s q), $
$ omega^2=2(1-cos q)+2g(1-cos kappa), $
where $m,n$ are integers and $T_P$ is a Chebyshev polynomial. For 13 strands and a three-row shift the polynomial has degree 13, with a mode-dependent argument. The permutation itself has order $P Z slash gcd(Z,s)$.

*Finite-period restriction.* Put $y=2 cos kappa$, $B_0=2$, $B_1=y$ and $B_(j+1)=y B_j-B_(j-1)$. Then $B_j=2 cos(j kappa)$. Since $P Z kappa$ is a multiple of $2 pi$, $y$ solves the monic integer polynomial $B_(P Z)(y)-2=0$. Any rational root is an integer. Thus $cos kappa=1/3$ would require the impossible rational root $2/3$. This argument addresses a finite periodic phase only.

Direct diagonalization of nine periodic lattices with 8,190 modes gave a maximum squared-frequency discrepancy of $4.09 times 10^(-14)$. The global phase calculation and the local parity calculation have different symmetry assumptions.


#pagebreak()
#head[06   /   SECONDARY ANALYSIS][What the archived contacts measure]
We reanalyzed two *14-strand* trajectories from the coarse-grained microtubule model of Xue and colleagues.#cite[4,5] Each strand has 40 dimers of 40 sites. The GDP run supplies 288 frames and the GTP run supplies 290. The ratios below are our calculations.

#sub[6.1   Frozen contact curvature]
For each adjacent interface take origin layers 4–36 inclusive, numbering from one. Include both observed offsets at the closure, +1 and +2 dimer layers. For each active pair potential $V$ at distance $rho$, define $t$ as the dot product of the pair unit vector with the test direction. The projected second derivative for a fixed direction is
$ h = V''(rho) t^2 + (V'(rho))/rho (1-t^2). $
We sum contributions from the archived Lennard–Jones and soft terms with fixed cutoff membership, divide by 33 origin layers and compare the closure to the mean of 13 ordinary interfaces. The test direction is the archive axis or the normalized transverse chord between same-layer dimer centroids. All ratios divide time averages. Units for the two curvature columns are kcal mol⁻¹ Å⁻² per origin dimer.

#tab((1fr,auto,auto,auto),
  [State and projection],[Seam],[Ordinary],[Seam / ordinary],
  [GDP  ·  axial],[0.25657],[0.58240],[0.44054],
  [GTP  ·  axial],[0.32413],[0.72938],[0.44439],
  [GDP  ·  transverse],[0.96561],[1.93800],[0.49825],
  [GTP  ·  transverse],[1.12411],[3.28314],[0.34239])
#fig("curvature",4)[Framewise transverse curvature ratios in gray. Colored curves divide trailing 20-frame means. The first and last 50 frames give 0.566 and 0.436 for GDP, and 0.381 and 0.315 for GTP. Correlated frames from one run per state cannot establish between-run uncertainty.]

#sub[6.2   Contact count and orientation]
There are 5.03 versus 9.40 active contacts per dimer for GDP and 5.48 versus 11.68 for GTP, seam first. Transverse ratios per active contact are 0.930 and 0.730. Aiming the seam chord at the mean of the two offset centroids gives per-dimer ratios of 0.50051 and 0.34671.

#pagebreak()
#head[07   /   PARAMETER SENSITIVITY][A reversal under a change of reference]
The absolute transverse curvature of the GTP seam is larger than that of the GDP seam. Yet its ratio to its own ordinary contact is smaller, because the ordinary GTP value rises more. We test how that choice propagates into the current calculation.

#sub[7.1   Within-state contrasts]
Set $r$ equal to each state's transverse ratio from Section 6. Hold $g=0.25$, $s=3$, $Z=60$ and $gamma=0.03$. Apply a unit point force to row 30 of the last strand. Use axial alternation $a=0$ or 0.2. These are illustrative substitutions. The 14-strand archive supplies no direct calibration of the masses, frequencies or damping of the 12- and 13-strand networks.

#fig("proxy",5)[Native grids for each model. The vertical guide marks the reference frequency. The shaded interval spans 2.10–2.20. Curves for the two axial alternations nearly coincide. The ordinary case has full closure stiffness.]

At $omega_C$ the 13-strand case with $a=0$ gives 35.900% for the intact closure, 6.385% for the GDP proxy and 2.228% for the GTP proxy. The table reports the *mean signed percentage* over the same upper band in all cases. It uses Simpson quadrature of $100 F(omega)$ on 101 common frequencies, divided by the band width. Changing from 51 to 101 points shifted the means by less than 0.000006 percentage points.

#tab((1fr,auto,auto,auto,auto),
[Strands and a],[Intact],[GDP],[GTP, own ref.],[GTP, GDP ref.],
[12   /   0],[37.951%],[9.632%],[4.327%],[13.315%],
[12   /   0.2],[37.734%],[9.603%],[4.315%],[13.273%],
[13   /   0],[37.745%],[9.289%],[3.962%],[13.025%],
[13   /   0.2],[37.586%],[9.247%],[3.944%],[12.965%])

#sub[7.2   Common reference]
The last column divides both seam curvatures by the ordinary GDP curvature, keeping the model's ordinary springs fixed. The GTP multiplier becomes $1.12411 slash 1.93800 approx 0.58003$. This reverses the ordering in all four band comparisons and at the fixed frequency. The first mapping compares relative contrasts. The second tests sensitivity to the absolute seam values on a shared scale. Neither models a hydrolysis event. A biological comparison would require a consistent mapping of all contacts, mass and damping in each state.

#pagebreak()
#head[08   /   DISCUSSION][Connectivity, stiffness and validation]
#sub[8.1   A static question about cohesion]
How much does the closing contact contribute to holding the cylinder together? The answer depends on the deformation. Clamp all sites of the first strand at displacement zero and all sites of the last strand at one. Allow the other sites of an open cylinder to equilibrate. With $0 <= s < Z$, the static stiffness under this specific load is
#band[$ k_"eff"= g (r(Z-s)+Z/(P-1)). $]
The $Z-s$ direct springs act in parallel. On the long route the equilibrium is $x_(p,z)=p slash (P-1)$, independent of row. Every axial spring is unstrained, and the two ordinary lateral forces at each free site cancel. This is the unique minimum because the free sites are connected to fixed endpoints through positive springs. Each row therefore contributes $g slash (P-1)$ along the long route.

At the reference geometry the intact stiffness is 15.50 and the cut stiffness is 1.25. Removing 57 links leaves a connected sheet with *8.06%* of the original opening stiffness. A direct equilibrium solve across 72 cases agreed to $1.07 times 10^(-14)$ in absolute error. The stiffness depends on the number of surviving links. The local third moment instead detects their registry.

#sub[8.2   What the calculations support]
A driven pair can dissipate more power per strand than its surroundings and still supply power to them. The location of the strong relative-loss peak in the reference experiment follows the source mismatch. The high-frequency sensitivity to spring weakening persists when the current is measured on the springs themselves. No one-way transport, seam-specific thermal reservoir or biological coherence lifetime follows from these results.

The exact local identity depends on axial alternation and parity. The global phase relation concerns a homogeneous periodic graph. Neither singles out 13 strands. To test whether 13 has a special mechanical role would require specifying a size-dependent observable and a comparison against other circumferences before selecting a frequency.

#sub[8.3   Numerical checks and scope]
A dense normal-mode expansion and a separate implementation using an incidence matrix, axial-major indexing and sparse complex LU provide two solution paths. Over the reported sparse checks the largest absolute local balance error was $5.71 times 10^(-16)$. The largest point-reciprocity residual was $2.02 times 10^(-15)$. An independent energy finite difference at the first frame of each archive state agreed with the projected curvatures to within $4 times 10^(-8)$.

The scalar cylinder omits vector displacements, calibrated contact tensors, solvent dynamics and thermal noise. The sweeps establish numerical consistency inside this approximation. A useful follow-up would fix the forcing protocol and the contact mapping in advance, then predict signed currents on independent geometries with matched detectors and explicit energy accounting.


#pagebreak()
#head[09   /   RESEARCH RECORD][Reproduction and references]
#sub[Data and code availability]
The companion Git repository #text(font:sans,size:9.5pt)[Crimson-OS-Seam-Dynamics] includes the calculation scripts, results, vector figures, test suite and editable manuscript. No external service is required to run the scalar models. The default build uses the included derived contact tables. To verify those tables from the source archive, supply the 40-layer ZIP from reference 5. The reanalysis reads saved coordinates and coefficients directly. It does not run a molecular simulation.

#band[
  #set text(size:9pt)
  #set par(justify:false)
  #raw("python -m pip install -r requirements.txt\npython reproduce.py\npython reproduce.py --archive /path/to/long_mt_simulation.zip",block:true)
]
#sub[Scope of the sweeps]
The parity sweep uses shifts −4 to 4, axial alternations −0.2, 0, 0.1 and 0.2, and lateral stiffnesses 0.125, 0.25 and 1. For 24 rows the strand counts are 5, 8, 11, 12, 13, 14 and 17. For 60 rows they are 12 and 13. Both end conditions are tested. The phase calculation uses 12–14 strands at 30, 60 and 120 rows with shift 3 and lateral stiffness 0.25.

#sub[Provenance and review status]
The work grew from Matt Gibson's Crimson OS research on graph models and the Logos invariant.#cite[6] The appendix records a retrospective numerical comparison. None of the text totals enter the mechanical solvers. The accompanying correction records the withdrawal of the earlier heat-sink interpretation.

OpenAI Codex assisted with analysis, programming, numerical checks, figures and writing. Independent implementations check the calculations within the model. This preprint has not undergone peer review or external replication.

© 2026 Matthew Scott Gibson. The paper, figures and original data are available under #link("https://creativecommons.org/licenses/by/4.0/")[CC BY 4.0]. The code uses the #link("https://www.apache.org/licenses/LICENSE-2.0")[Apache License 2.0]. Third-party material retains its original terms.

#sub[References]
#let ref(n, t) = block(above:8pt,below:8pt)[#set par(leading:3pt,justify:false)
  #set text(size:10.9pt)
  #grid(columns:(18pt,1fr),text(fill:wine,weight:"bold")[#n.],t)]
#let doi(x) = link("https://doi.org/"+x)[#x]
#ref(1)[H. Sui and K. H. Downing. Structural basis of interprotofilament interaction and lateral deformation of microtubules. _Structure_ *18*, 1022–1031 (2010). #doi("10.1016/j.str.2010.05.010")]
#ref(2)[S. Zhang, J. Ren and B. Li. Multiresonance of energy transport and absence of heat pump in a force-driven lattice. _Physical Review E_ *84*, 031122 (2011), Eq. 8. #doi("10.1103/PhysRevE.84.031122")]
#ref(3)[F. Maurin. Bloch theorem with revised boundary conditions applied to glide and screw symmetric, quasi-one-dimensional structures. _Wave Motion_ *61*, 20–39 (2016). #doi("10.1016/j.wavemoti.2015.10.008")]
#ref(4)[W. Xue, J. Wu, T. Bidone and G. A. Voth. Lattice instability drives formation of protofilament clusters at the microtubule plus-end tips. _Biophysical Journal_ *125*, 1516–1531 (2026). #doi("10.1016/j.bpj.2026.02.013")]
#ref(5)[W. Xue. _Microtubule CGMD_, v1.0. Zenodo (2025). #doi("10.5281/zenodo.16995325"). Contact and curvature tables derived from the archive under #link("https://creativecommons.org/licenses/by/4.0/")[CC BY 4.0].]
#ref(6)[M. Gibson. #link("https://github.com/ultranetcommand-neo/Crimson-OS/blob/2c80015f5f19d85ddefcbb2c11713324fdf7082e/Geometric_Unity_Validation/The_Logos_Invariant_Monolith.tex")[The Logos Invariant Monolith] and #link("https://github.com/ultranetcommand-neo/Crimson-OS/blob/2c80015f5f19d85ddefcbb2c11713324fdf7082e/Geometric_Unity_Validation/chebyshev_13.py")[Chebyshev calculation]. Crimson OS research repository, revision 2c80015.]
#ref(7)[Text witnesses for Appendix A. #link("https://biblehub.com/texts/genesis/1-1.htm")[Genesis 1:1], Westminster Leningrad Codex, consonants. M. W. Holmes, ed., _The Greek New Testament, SBL Edition_ (2010), #link("https://www.biblegateway.com/passage/?search=John+1%3A1&version=SBLGNT")[John 1:1] and #link("https://www.biblegateway.com/passage/?search=Colossians+1%3A15-17&version=SBLGNT")[Colossians 1:17].]

#pagebreak()
#head[APPENDIX A   /   EXPLORATORY ARITHMETIC][The 39 rows between two triangles]
In Gibson's reading, the Logos of John 1 and the Son in Colossians 1 are Christ. The description of all things holding together in Colossians 1:17 motivates a question about cohesion. Section 8 gives one mechanical definition. Here we examine a separate proposal about the numbers assigned to the texts.#cite[6,7]

#sub[An exact decomposition]
Write $Delta_n=n(n+1)/2$ for a triangular number. The Hebrew letter sums for YHWH and Elohim give $26+86=112$. Counting the subscript iota in the Greek totals, the three verse sums admit this decomposition.
$ G=2701=37 times 73=Delta_73, quad J=3627=39 times 93=Delta_112-Delta_73, $
$ C=6666=G+J+338=Delta_112+2 times 13^2. $
#fig("arithmetic",6)[Left, rows 1–73 contribute the Genesis total. Rows 74–112 contribute the John total. Right, the remaining difference to the Colossians total shown as two enlarged squares. The square arrangement is a choice of representation.]

The added rows number $112-73=39$, with mean $(74+112)/2=93$. Their product follows from summing consecutive integers. Both $37 times 73$ and $39 times 93$ display reversed digits in decimal. The triangular identities survive a change of numeral base.

#sub[What survives changes to the text?]
Let $G$, $J$ and $C$ denote the three sums. Counting the single subscript iota adds ten to each Greek verse. The last two rows omit one or both final nus in Colossians, at 50 each.
#tab((1fr,auto,auto,auto,auto),
[Rule],[J],[G + J],[C],[C − G − J],
[Count subscript],[3,627],[6,328],[6,666],[338],
[Omit subscript],[3,617],[6,318],[6,656],[338],
[Count, drop one nu],[3,627],[6,328],[6,616],[288],
[Count, drop two nus],[3,627],[6,328],[6,566],[238])
*Conditional reconstruction.* Assume $C-G-J=2P^2$ and $112-73=P s$. Positive integers then give $P=13$, $s=3$ when the full triangular identity holds. Dropping one nu gives $2 times 12^2$, but 12 does not divide 39. These equations were chosen after the geometry was known. A predictive test would fix the mapping in advance and identify an independent mechanical outcome.
