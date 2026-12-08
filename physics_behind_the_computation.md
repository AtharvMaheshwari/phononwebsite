# The physics behind the computations on the phonon website

This document explains every physical quantity the website computes from phonon eigenvectors:

* the animation;
* the phonon angular momentum $\mathbf J$;
* helicity and cycloidicity;
* the symmetry analysis;
* the pseudo-angular momentum (PAM);
* the symmetry-operation viewer.

For each one it gives the definitions and the derivations, the conventions chosen and why, and where the code implements it. It is written so that a report can be built from it. Equations use GitHub/LaTeX math.

| Topic | Code |
|---|---|
| conventions, symmetry operator, PAM formula, numerics | `src/phonon_physics.js` |
| loop over the band path, choice of rotation, results | `src/phonon_properties.js` |
| space group (spglib, WASM) and little groups of the path | `src/symmetry.js` |
| animation | `src/vibcrystal.js` (`getPhaseFactors`), `src/phononwebpage.js` (`getVibrations`) |
| symmetry-operation viewer | `src/symmetryvisualizer.js` |
| plot colouring | `src/phononhighcharts.js`, `src/phononwebpage.js` |
| independent reference implementation (Python) | `python/phononweb/pam.py`, `python/phononweb/chirality.py` |
| tests with known answers | `test/physics.test.mjs`, `python/phononweb/tests/test_physics_reference.py` |

---

## 1. Lattice dynamics and the two eigenvector conventions

### 1.1 Equations of motion

Atoms are labelled by the cell $\mathbf L$, a lattice vector, and by the atom $\kappa$ in the primitive cell. The equilibrium position is $\mathbf L+\boldsymbol\tau_\kappa$ and the mass is $m_\kappa$. In the harmonic approximation, the displacements $\mathbf u_{\kappa}(\mathbf L,t)$ obey

$$
m_\kappa\,\ddot u_{\kappa\alpha}(\mathbf L,t) = -\sum_{\kappa'\beta\mathbf L'} \Phi_{\alpha\beta}(\kappa\mathbf L;\kappa'\mathbf L')\,u_{\kappa'\beta}(\mathbf L',t),
$$

where $\Phi$ are the interatomic force constants. Translational symmetry means $\Phi$ depends only on $\mathbf L'-\mathbf L$. Plane waves therefore decouple. There are two common ways of writing them.

**Convention A (no atomic phase)**, used by Quantum ESPRESSO among others:

$$
\mathbf u_\kappa(\mathbf L,t)=\frac{1}{\sqrt{m_\kappa}}\,\mathbf e_\kappa\,e^{i(\mathbf q\cdot\mathbf L-\omega t)},\qquad
D^{A}_{\kappa\alpha,\kappa'\beta}(\mathbf q)=\sum_{\mathbf L'}\frac{\Phi_{\alpha\beta}(\kappa\mathbf 0;\kappa'\mathbf L')}{\sqrt{m_\kappa m_{\kappa'}}}\,e^{i\mathbf q\cdot\mathbf L'} .
$$

**Convention B (with atomic phase)**, used by phonopy, which is the source of the phonondb data:

$$
\mathbf u_\kappa(\mathbf L,t)=\frac{1}{\sqrt{m_\kappa}}\,\tilde{\mathbf e}_\kappa\,e^{i(\mathbf q\cdot(\mathbf L+\boldsymbol\tau_\kappa)-\omega t)},\qquad
D^{B}_{\kappa\alpha,\kappa'\beta}(\mathbf q)=\sum_{\mathbf L'}\frac{\Phi_{\alpha\beta}(\kappa\mathbf 0;\kappa'\mathbf L')}{\sqrt{m_\kappa m_{\kappa'}}}\,e^{i\mathbf q\cdot(\mathbf L'+\boldsymbol\tau_{\kappa'}-\boldsymbol\tau_\kappa)} .
$$

In both cases $D(\mathbf q)\,\mathbf e=\omega^2\mathbf e$. $D$ is Hermitian, so the eigenvectors of one $\mathbf q$ form an orthonormal set, $\sum_{\kappa\alpha}e^{\nu *}_{\kappa\alpha}e^{\nu'}_{\kappa\alpha}=\delta_{\nu\nu'}$. The two conventions differ only by a phase per atom:

$$
\tilde{\mathbf e}_\kappa=\mathbf e_\kappa\,e^{-i\mathbf q\cdot\boldsymbol\tau_\kappa}.
$$

Physical results never depend on the convention. **Formulas that compare different atoms do**: the symmetry operator of §5 is one of them, and so is the animation. In the code the convention is the flag `phonon.addatomphase` (`true` means B). In the formulas below it appears as $c=1$ for B and $c=0$ for A.

### 1.2 Eigenvectors versus displacement patterns

Files do not always store $\mathbf e$. Some store a displacement pattern $\mathbf v_\kappa\propto \mathbf e_\kappa/\sqrt{m_\kappa}$:

* QE `dynmat` output is mass-scaled;
* phonondb files use `"mode_amplitude_convention": "avg-mass-normalized"`, i.e. $\mathbf v_\kappa=\sqrt{\bar m/m_\kappa}\,\mathbf e_\kappa$;
* phonopy `band.yaml` stores true eigenvectors.

For the animation a displacement pattern is exactly what is needed. For $\mathbf J$ and the PAM it is not: both are defined with the orthonormal $\mathbf e$ (§3, §5). In a crystal with a single element the difference is only an overall factor, which normalisation removes. With several species it changes the answer.

**How the website decides** (`detectVectorConvention`). Eigenvectors of one $\mathbf q$ are orthogonal in the plain metric, $\sum \mathbf e^{*}\cdot\mathbf e'=0$. Displacement patterns are orthogonal in the mass metric, $\sum_\kappa m_\kappa\,\mathbf v^{*}_\kappa\cdot\mathbf v'_\kappa=0$. The code measures the off-diagonal overlaps in both metrics on a few $\mathbf q$-points and picks the metric in which the vectors are orthogonal. It then converts and normalises:

$$
\mathbf e_\kappa = \frac{\sqrt{m_\kappa}\,\mathbf v_\kappa}{\big(\sum_{\kappa'} m_{\kappa'}|\mathbf v_{\kappa'}|^2\big)^{1/2}}.
$$

**How the website decides between conventions A and B** (`detectAtomPhaseConvention`). The operator $D(g)$ of §5 maps the eigenvectors of a degenerate level onto themselves *only* if it is written in the convention the data actually use. The code builds $D(g)$ both ways on a few $\mathbf q$-points and measures the "leakage", $1-|\lambda|$ (§6.3). It overrides the flag stored in the file only when one convention leaks and the other does not.

This test found that the phonondb/phonopy files are in convention B although they were loaded with `addatomphase=false`. For example, Si had leakage 13.0 against 0.000, and Al₄Li₄O₈ had 121.5 against 0.000. Before the fix, every such material was therefore *animated* with wrong relative phases between the atoms of the cell at $\mathbf q\neq 0$. The detected value is now used for the animation as well.

---

## 2. The animation

The displayed displacement of atom $\kappa$ in the repeated cell $\mathbf L$ (`getVibrations`, `getPhaseFactors`) is

$$
\mathbf u_\kappa(\mathbf L,t)=A\;\mathrm{Re}\Big[\mathbf v_\kappa\,e^{\,2\pi i(\mathbf q_{\rm red}\cdot\mathbf L_{\rm red}+c\,\mathbf q_{\rm red}\cdot\boldsymbol\tau_{\kappa,\rm red})}\;e^{-i\omega t}\Big].
$$

Here $A$ is the amplitude slider, and reduced coordinates satisfy $\mathbf q\cdot\mathbf r=2\pi\,\mathbf q_{\rm red}\cdot\mathbf r_{\rm red}$.

**Time sign.** The spatial factor is $e^{+i\mathbf q\cdot\mathbf L}$. A travelling wave moving along $+\mathbf q$ therefore needs $e^{-i\omega t}$. That is the convention in which all of §3–§5 are derived, and in which $D(\mathbf q)$ is the dynamical matrix of the file. The code used to use $e^{+i\omega t}$, so on screen every mode rotated in the opposite sense to its computed $\mathbf J$. It now uses $e^{-i\omega t}$. The browser test `animation rotates in the sense given by J` checks, atom by atom, that the on-screen sense of rotation agrees with the sign of the atom's angular momentum.

---

## 3. Phonon angular momentum

### 3.1 Classical derivation

The mechanical angular momentum of the vibration, with each atom measured from its own equilibrium position, is $\mathbf J=\sum_{\kappa\mathbf L} m_\kappa\,\mathbf u_\kappa\times\dot{\mathbf u}_\kappa$. For one atom of one mode, write $\mathbf u=\mathrm{Re}[\mathbf w\,e^{-i\omega t}]/\sqrt m$ with $\mathbf w=a\,\mathbf e$; the Bloch phase is constant in time and is absorbed into $a$. Then

$$
m\,\mathbf u\times\dot{\mathbf u}=\tfrac14\big(\mathbf w e^{-i\omega t}+\mathbf w^{*}e^{i\omega t}\big)\times\big(-i\omega\,\mathbf w e^{-i\omega t}+i\omega\,\mathbf w^{*}e^{i\omega t}\big).
$$

Averaging over a period keeps only the cross terms:

$$
\overline{m\,\mathbf u\times\dot{\mathbf u}}=\tfrac{i\omega}{4}\big(\mathbf w\times\mathbf w^{*}-\mathbf w^{*}\times\mathbf w\big)=\tfrac{i\omega}{2}\,\mathbf w\times\mathbf w^{*},
\qquad (\mathbf w\times\mathbf w^{*})_z=-2i\,\mathrm{Im}(w_x^{*}w_y),
$$

so $\overline{J_z}=\omega|a|^2\,\mathrm{Im}(e_x^{*}e_y)=\frac{|a|^2\omega}{2}\cdot 2\,\mathrm{Im}(e_x^{*}e_y)$. The time-averaged energy of the same motion is $E=|a|^2\omega^2/2$ (twice the average kinetic energy). Therefore $\overline{J_z}=(E/\omega)\cdot2\,\mathrm{Im}(e_x^*e_y)$. For one phonon $E=\hbar\omega$, so the angular momentum per phonon is $\hbar$ times

$$
\boxed{\;J_z=\sum_\kappa 2\,\mathrm{Im}\!\left(e^{*}_{\kappa x}\,e_{\kappa y}\right),\quad J_x=\sum_\kappa 2\,\mathrm{Im}\!\left(e^{*}_{\kappa y}\,e_{\kappa z}\right),\quad J_y=\sum_\kappa 2\,\mathrm{Im}\!\left(e^{*}_{\kappa z}\,e_{\kappa x}\right)\;}
$$

This is the phonon angular momentum of Zhang and Niu, $l_\alpha=\hbar\,\mathbf e^{\dagger}M_\alpha\mathbf e$ with $(M_\alpha)_{\beta\gamma}=-i\varepsilon_{\alpha\beta\gamma}$. It lies between $-1$ and $1$ (in units of $\hbar$). It is what the website shows (`angularMomentum` in `phonon_physics.js`).

### 3.2 Circular basis

Define for each atom $|R\rangle=(\hat x+i\hat y)/\sqrt2$ and $|L\rangle=(\hat x-i\hat y)/\sqrt2$. Then

$$
J_z=\sum_\kappa\big(|\langle R_\kappa|\mathbf e\rangle|^2-|\langle L_\kappa|\mathbf e\rangle|^2\big),
$$

because $|e_x\mp i e_y|^2/2=\tfrac12(|e_x|^2+|e_y|^2)\pm\mathrm{Im}(e_x^*e_y)$. With the time factor $e^{-i\omega t}$, $\mathrm{Re}[(\hat x+i\hat y)e^{-i\omega t}]=(\cos\omega t,\sin\omega t)$, which is counter-clockwise about $+z$. So **$J_z=+1$ means counter-clockwise motion seen from $+z$**. The JS and Python tests check $\mathbf e=(1,i,0)/\sqrt2\Rightarrow\mathbf J=(0,0,1)$.

### 3.3 Why $\mathbf e$ and not the displacement pattern

$m\,\mathbf u\times\dot{\mathbf u}=(\sqrt m\mathbf u)\times(\sqrt m\dot{\mathbf u})$, and $\sqrt m\,\mathbf u\propto\mathbf e$. If displacement patterns were used without the mass factor, light atoms would be over-weighted. The result would also not be bounded by $\pm1$.

### 3.4 Degenerate modes: the result depends on the basis

If $\omega_1=\omega_2$, any unitary mix of $\mathbf e^{1},\mathbf e^{2}$ is an equally valid eigenvector. Linear modes have $J=0$, but $(\mathbf e^{1}\pm i\mathbf e^{2})/\sqrt2$ can have $J=\pm1$. Only the sum of $\mathbf J$ over a degenerate manifold is basis-independent. A per-band $\mathbf J$ is meaningful only once a basis has been fixed by a physical criterion.

The website fixes it with symmetry. On segments where a rotation axis exists, the degenerate modes are rotated into eigenvectors of that rotation (§6). Those modes are the circularly polarised "chiral phonons", and they are the ones animated, plotted and shown in the symmetry viewer. Where no axis exists, the basis of the input file is kept.

---

## 4. Helicity and cycloidicity

Let $\hat{\mathbf q}$ be the **Cartesian** unit vector along $\mathbf q$:

$$
\mathbf q_{\rm cart}=\sum_i q_{{\rm red},i}\,\mathbf b_i,\qquad \mathbf b_i\cdot\mathbf a_j=\delta_{ij}.
$$

Then

$$
\text{helicity }h=\mathbf J\cdot\hat{\mathbf q},\qquad \text{cycloidicity }\mathbf C=\hat{\mathbf q}\times\mathbf J .
$$

The helicity is the component of the angular momentum along the propagation direction: screw-like, helical motion. $|\mathbf C|$ is the component perpendicular to it, i.e. rotation in a plane that contains $\mathbf q$ (cycloid-like motion). At Γ, $\hat{\mathbf q}$ is undefined and both are set to 0.

**What was wrong before.** The old code built $\hat{\mathbf q}$ from the *reduced* coordinates as if they were Cartesian. That is only right for an orthogonal lattice with equal axes. In graphene, reduced $(\tfrac12,0,0)$ points at 30° from Cartesian $x$. The old code also recomputed these values after the main calculation and overwrote it. Both problems are fixed; the test `helicity and cycloidicity use the Cartesian direction of q` covers the hexagonal case.

---

## 5. Symmetry of the crystal and of the phonons

### 5.1 Space-group operations

A space-group operation $g=\{R|\mathbf t\}$ (Seitz notation) maps $\mathbf x\mapsto R\mathbf x+\mathbf t$. spglib, compiled to WebAssembly (`src/symmetry.js`), returns $R$ as an integer matrix in reduced (lattice) coordinates and $\mathbf t$ in reduced coordinates. In Cartesian coordinates $R_{\rm cart}=A R A^{-1}$, where $A$ has the lattice vectors as columns.

### 5.2 Action on wavevectors and the little group

$R$ acts on Cartesian $\mathbf q$ as $\mathbf q\mapsto R_{\rm cart}\mathbf q$. In reduced reciprocal coordinates this becomes $\mathbf q_{\rm red}\mapsto (R^{-1})^{T}\mathbf q_{\rm red}$, because $\mathbf q\cdot\mathbf r$ must be invariant. The **little group** of $\mathbf q$ is the set of $g$ with

$$
R\mathbf q=\mathbf q+\mathbf G,\qquad \mathbf G\ \text{a reciprocal lattice vector}.
$$

Only operations of the little group map the modes at $\mathbf q$ onto modes at the same $\mathbf q$. In the code `rotateReducedQ` implements $(R^{-1})^T$. The old PAM code used $R\mathbf q$ instead, which is wrong whenever the lattice is not orthonormal.

**Lines and points.** Let $\mathbf q(s)=\mathbf q_0+s\,\mathbf d$ lie along a straight segment. An operation belongs to the little group of *every* point of the segment only if $R\mathbf d=\mathbf d$. For a proper rotation this means that **its axis is parallel to the segment**. At the end points (Γ, K, X, …) the little group is usually larger.

The site splits the path into straight segments: at every line break *and* at every high-symmetry point (`symmetrySegments`). For each segment it computes the little group at a point strictly inside it. The old code split only at line breaks. Graphene's Γ–M–K–Γ path was therefore one segment, and its "little group" was taken from a single point near K.

---

## 6. How a symmetry operation acts on a phonon eigenvector

### 6.1 Derivation

$g$ maps atom $(\kappa,\mathbf L)$ to atom $(\kappa',\mathbf L')$. For $\mathbf L=0$ write

$$
R\boldsymbol\tau_\kappa+\mathbf t=\boldsymbol\tau_{\kappa'}+\mathbf T_\kappa,\qquad \kappa'=p(\kappa),\ \mathbf T_\kappa\ \text{a lattice vector},
$$

so that in general $\mathbf L'=R\mathbf L+\mathbf T_\kappa$. Let $g$ act *actively* on a displacement field: the atom that ends up at $(\kappa',\mathbf L')$ carries the rotated displacement,

$$
(g\mathbf u)_{\kappa'}(\mathbf L')=R\,\mathbf u_\kappa(\mathbf L).
$$

Because $g$ is a symmetry, $g\mathbf u$ is again a solution with the same $\omega$.

**Convention A.** Insert $\mathbf u_\kappa(\mathbf L)=\mathbf e_\kappa e^{i\mathbf q\cdot\mathbf L}/\sqrt{m_\kappa}$ and $\mathbf L=R^{-1}(\mathbf L'-\mathbf T_\kappa)$. Then use $\mathbf q\cdot R^{-1}\mathbf x=(R\mathbf q)\cdot\mathbf x=(\mathbf q+\mathbf G)\cdot\mathbf x$ and $e^{i\mathbf G\cdot\mathbf L'}=1$:

$$
(g\mathbf u)_{\kappa'}(\mathbf L')=\frac{1}{\sqrt{m_{\kappa'}}}\Big[e^{-i(\mathbf q+\mathbf G)\cdot\mathbf T_\kappa}R\,\mathbf e_\kappa\Big]e^{i\mathbf q\cdot\mathbf L'} .
$$

**Convention B.** With $\mathbf u_\kappa(\mathbf L)=\tilde{\mathbf e}_\kappa e^{i\mathbf q\cdot(\mathbf L+\boldsymbol\tau_\kappa)}/\sqrt{m_\kappa}$ and $\mathbf L+\boldsymbol\tau_\kappa=R^{-1}(\mathbf L'+\boldsymbol\tau_{\kappa'}-\mathbf t)$:

$$
(g\mathbf u)_{\kappa'}(\mathbf L')=\frac{1}{\sqrt{m_{\kappa'}}}\Big[e^{\,i\mathbf G\cdot\boldsymbol\tau_{\kappa'}-i(\mathbf q+\mathbf G)\cdot\mathbf t}R\,\tilde{\mathbf e}_\kappa\Big]e^{i\mathbf q\cdot(\mathbf L'+\boldsymbol\tau_{\kappa'})} .
$$

The square brackets define the **representation matrix** $D(g)$ on eigenvectors:

$$
\boxed{\big(D(g)\,\mathbf e\big)_{p(\kappa)}=\phi_\kappa\,R_{\rm cart}\,\mathbf e_\kappa,\qquad
\phi_\kappa=\begin{cases}e^{-2\pi i(\mathbf q+\mathbf G)_{\rm red}\cdot\mathbf T_{\kappa,\rm red}} & c=0\\[2pt] e^{\,2\pi i[\mathbf G_{\rm red}\cdot\boldsymbol\tau_{p(\kappa),\rm red}-(\mathbf q+\mathbf G)_{\rm red}\cdot\mathbf t_{\rm red}]} & c=1\end{cases}}
$$

This is `buildSymmetryOperator`. It is stored sparsely: a permutation, one $3\times3$ rotation and one phase per atom. Applying it costs $O(N)$; the old dense $3N\times3N$ matrices cost $O(N^2)$ to apply and $O(N^3)$ in products.

Properties:

* $D(g)$ is unitary.
* $D(g)$ commutes with $D(\mathbf q)$.
* $D(g_1g_2)=D(g_1)D(g_2)$, up to the Bloch factors of the translations.
* It maps every eigenspace of $D(\mathbf q)$ onto itself.

**What the old code missed.** All three earlier copies (JS engine, symmetry viewer, Python) used only $e^{-i\mathbf G\cdot\boldsymbol\tau}$. They dropped the translation phase $e^{-i(\mathbf q+\mathbf G)\cdot\mathbf t}$, respectively $e^{-i(\mathbf q+\mathbf G)\cdot\mathbf T}$, and ignored the convention flag. The fractional translation of a screw axis was thus absent from the operator. That is why the "uncompensated" PAM looked quantised along screw axes, and why adding the compensation (§7) then made it drift. With the complete operator it is the other way round (§7.3).

### 6.2 Degenerate manifolds: symmetry-adapted modes

Take the modes of one frequency level, $\{\mathbf e^{1},\dots,\mathbf e^{d}\}$. $D(g)$ maps their span onto itself, so the $d\times d$ matrix

$$
M_{ab}=\langle\mathbf e^{a}|D(g)|\mathbf e^{b}\rangle
$$

is unitary. Its eigenvectors $\mathbf c$ give the **symmetry-adapted modes** $\sum_b c_b\mathbf e^{b}$, which satisfy $D(g)\mathbf e=\lambda\mathbf e$ with $|\lambda|=1$. These are the modes the site uses (§3.4).

### 6.3 Numerics (`diagonalizeInSubspace`)

**Finding degenerate levels.** Interpolated data split exact degeneracies slightly. For example, the two lowest modes at graphene's K differ by 0.2 cm⁻¹ in the file. A level is therefore first grouped with a tight tolerance (0.05 cm⁻¹). Only if a symmetry operator then fails to map a group onto itself is it regrouped with a loose one (1 cm⁻¹). Merging two accidentally close bands is harmless, because $D(g)$ separates them again by their different $\lambda$.

**Diagonalising the unitary $M$** with a real symmetric (Jacobi) solver. Form the Hermitian matrix

$$
H=\frac{M+M^\dagger}{2}+c\,\frac{M-M^\dagger}{2i},
$$

which has the same eigenvectors and maps an eigenphase $\varphi$ to $\cos\varphi+c\sin\varphi$. Diagonalise it through its real $2d\times2d$ embedding. Each eigenvalue appears twice, and Gram–Schmidt removes the copy. The map $\varphi\mapsto\cos\varphi+c\sin\varphi$ is not one-to-one: two phases symmetric about $\arctan c$ collide. Along a screw axis the phases drift with $\mathbf q$, so this happens at isolated $\mathbf q$. The code therefore tries three values of $c$ and keeps the cleanest result. There is a test for exactly this collision.

**Leakage.** For every resulting vector the code computes $\lambda=\langle\mathbf e|D|\mathbf e\rangle$. If $1-|\lambda|>0.05$, the operator does not map the modes onto themselves. The reason can be a wrong convention, a group that is not really degenerate, or the LO–TO splitting at Γ (§7.5). The PAM is then reported as undefined instead of as a wrong number.

**Band identity.** Inside a degenerate level the adapted vectors are assigned to band indices so that each one overlaps most with the previous $\mathbf q$-point's vector of the same band. Frequencies and band order are never changed. The old code re-sorted bands with its own greedy matching, which could conflict with the band connection and with the Raman mode mapping.

---

## 7. Pseudo-angular momentum (PAM)

### 7.1 Definition

Let $g=\{C_n|\mathbf t\}$ be an $n$-fold rotation, or an $n_p$ screw, in the little group of $\mathbf q$. Applying it $n$ times gives a pure translation:

$$
g^n=\{E|\mathbf t_n\},\qquad \mathbf t_n=\sum_{k=0}^{n-1}C_n^{\,k}\mathbf t .
$$

For a pure rotation $\mathbf t_n=0$. For a screw $n_p$, $\mathbf t_n=p\,\mathbf c$, a lattice vector along the axis. A translation by $\mathbf t_n$ multiplies a Bloch wave by $e^{-i\mathbf q\cdot\mathbf t_n}$ (§6.1 with $R=1$). Hence every eigenvalue of $D(g)$ satisfies $\lambda^n=e^{-i\mathbf q\cdot\mathbf t_n}$, i.e.

$$
\boxed{\;D(g)\,\mathbf e=e^{-i\mathbf q\cdot\mathbf t_n/n}\;e^{-2\pi i\,m/n}\;\mathbf e,\qquad m\in\{0,1,\dots,n-1\}\;}
$$

The integer $m$, defined modulo $n$, is the **pseudo-angular momentum** of the mode with respect to $g$. It is what the site shows (`pamFromEigenvalue`):

$$
m=-\frac{n}{2\pi}\arg\!\Big(\lambda\,e^{\,i\mathbf q\cdot\mathbf t_n/n}\Big)\bmod n .
$$

### 7.2 The sign: why $e^{-2\pi i m/n}$

The sign is a convention, but it has to be **consistent with the sign of $\mathbf J$**. Take one atom on the axis, at Γ, moving counter-clockwise: $\mathbf e=(\hat x+i\hat y)/\sqrt2$, which has $J_z=+1$ (§3.2). A rotation by $\theta=2\pi/n$ gives

$$
R_\theta(\hat x+i\hat y)=(\cos\theta-i\sin\theta)\hat x+(\sin\theta+i\cos\theta)\hat y=e^{-i\theta}(\hat x+i\hat y).
$$

So $\lambda=e^{-2\pi i/n}$, and with the minus sign this gives $m=+1=J_z$. With the plus sign, the same counter-clockwise atom would get $m=-1$. This is the general rule:

**With the time factor $e^{-i\omega t}$ and $J_z=2\,\mathrm{Im}(e_x^*e_y)$, the convention $\lambda=e^{-2\pi i m/n}$ is the one in which an atom's own circular motion contributes $+J_z$ to $m$.**

It is also the sign in the reference script `nature_paper_chirality.py` (factor $-n/2\pi$). It is the form usually quoted from Zhang & Niu (2015), $C_3\,\mathbf u=e^{-i\frac{2\pi}{3}l^{\rm ph}}\mathbf u$; check this against the paper before quoting it in the report. Had the time factor been $e^{+i\omega t}$, both $\mathbf J$ and the sign would flip together. The physics does not change, but the two conventions must never be mixed. The old code mixed them: it used the $+$ sign together with $e^{+i\omega t}$ animation and the $e^{-i\omega t}$ formula for $\mathbf J$.

The tests check: the circular atom gives $m=+1$ under $C_4$. In graphene at Γ, the acoustic mode with $J_z=+1$ has $m=1$, and the one with $J_z=-1$ has $m=5\equiv-1$.

For even $n$, $m$ and $m+n/2$ can't be told apart from signs alone. That is why $m$ is shown in $\{0,\dots,n-1\}$ rather than in a symmetric range.

### 7.3 Spin and orbital parts; what "compensation" means

Zhang and Niu split the PAM into a *spin* part, from each atom's local circular motion, and an *orbital* part, from the Bloch phase picked up when the rotation moves an atom to an equivalent site, possibly in another cell:

$$
m \equiv m^{\rm s}+m^{\rm o}\pmod n .
$$

In the formula of §6.1 the spin part comes from $R\,\mathbf e_\kappa$, and the orbital part from the phases $\phi_\kappa$ together with the permutation of atoms. For a screw, $\lambda$ itself is not quantised: it contains the continuously varying factor $e^{-i\mathbf q\cdot\mathbf t_n/n}$. **Removing that factor ("compensation") is what makes $m$ an integer.** With the complete operator, the compensated value is therefore the physically quantised PAM. The old "uncompensated" option looked quantised only because the operator lacked the translation phase. The old labels "Exact Quantized Natively" and "Artificial Drift – Deprecated" had it backwards, and both options are replaced by a single one.

### 7.4 Which rotation is used, and where PAM is undefined

PAM is always defined **with respect to a chosen rotation**. The site uses (`generatorsAlongPath`):

* **inside a segment:** the highest-order proper rotation or screw of the line's little group. Its axis is necessarily parallel to the segment (§5.2).
* **at a high-symmetry point:** the highest-order proper rotation of the point's own, larger, little group. Among equal orders it prefers an axis along the path, then the smallest screw translation. The line's rotation is kept as a fallback (§7.5).
* **no proper rotation at all:** PAM is *undefined*. It is drawn in light grey and reported as "no rotation axis", not as 0. The old code printed 0, which is indistinguishable from a real $m=0$.

Consequence: the order $n$ can change along the path. In graphene $n=6$ at Γ, $n=3$ at K, and $n=2$ on the lines Γ–M, M–K and K–Γ, where only the in-plane $C_2$ along $\mathbf q$ survives. The famous valley chiral phonons of graphene and of transition-metal dichalcogenides are a property of the **K point**, where $C_3$ about $z$ is in the little group. The plot legend lists the values of $n$ along the path, and the mode readout prints `m (mod n)`. The old colour scheme guessed one global $n$ from the largest value on the path, so for $n=3$ the value $m=2$ was drawn as 0.

### 7.5 Γ in polar materials

Files that include the non-analytic (LO–TO) correction use, at Γ, frequencies that depend on the direction of approach. Those modes have only the symmetry of that direction, not the full point group. The site first tries the point's rotation. If it leaks, it uses the line's rotation instead. Without this, PAM at Γ of Al₄Li₄O₈ was undefined for half the modes; now all of them are defined.

### 7.6 Worked examples, as computed by the site

**Graphene** (QE data, convention A, two C atoms):

| point | $n$ | f (cm⁻¹) | $m$ | $J_z$ |
|---|---|---|---|---|
| Γ | 6 | 0 (in-plane acoustic pair) | 1, 5 | +1, −1 |
| Γ | 6 | 0 (ZA) | 0 | 0 |
| Γ | 6 | 895.0 (ZO) | 3 | 0 |
| Γ | 6 | 1588.0 (E₂g pair) | 2, 4 | −1, +1 |
| K | 3 | 535.5 / 535.7 (out-of-plane pair) | 2, 1 | 0 |
| K | 3 | 1001.8 | 0 | 0 |
| K | 3 | 1236.7 (in-plane pair) | 1, 2 | −1, +1 |
| K | 3 | 1312.3 | 0 | 0 |

Checks against group theory:

* ZO is odd under $C_6$, because the two sublattices swap and move oppositely. So $\lambda=-1$ and $m=3$.
* For E₂g, the spin part $\pm1$ plus the sublattice-exchange part gives $m=\mp2$.
* At Γ the acoustic modes are pure translations, so $m=J_z$.

**Silicon** (phonondb, convention B), on Γ–X at $\mathbf q_{\rm red}=(\tfrac14,0,\tfrac14)$. The axis is the $4_1$ screw of the diamond structure, $n=4$:

| f (cm⁻¹) | $m$ | helicity |
|---|---|---|
| 122.1 (TA pair) | 1, 3 | +0.80, −0.80 |
| 238.1 (LA) | 0 | 0 |
| 470.6 (TO pair) | 1, 3 | −0.80, +0.80 |
| 488.5 (LO) | 2 | 0 |

Two observations. First, $m=1$ comes with positive helicity in the TA pair but negative helicity in the TO pair: the orbital part (the screw moves each atom onto the other sublattice) makes PAM and $\mathbf J$ genuinely different quantities. Second, $|J|=0.8<1$ because each atom carries half of the mode's weight and rotates with $l_\kappa=0.4$ out of a possible 0.5. Both atoms rotate in the same sense, but their motion is not perfectly circular.

---

## 8. The symmetry-operation viewer

### 8.1 Where the symmetry element is

spglib's $\mathbf t$ depends on the choice of origin. Graphene's inversion, for example, comes out as "inversion + τ" with the old labels, although it is an ordinary inversion about the midpoint of a bond. The viewer now uses the **Seitz decomposition** (`seitzDecomposition`):

$$
\mathbf t_\parallel=P\,\mathbf t,\qquad P=\frac1k\sum_{j=0}^{k-1}R^{\,j},\qquad (1-R+P)\,\mathbf p=\mathbf t-\mathbf t_\parallel ,
$$

where $k$ is the order of $R$. $P$ projects onto the vectors that $R$ leaves fixed. $\mathbf t_\parallel$ is the **intrinsic** translation: the screw part along a rotation axis, or the glide part within a mirror plane. It does not depend on the origin; if it is a lattice vector it is dropped. $\mathbf p$ is a point of the symmetry element (axis, plane or centre), and

$$
\{R|\mathbf t\}\,\mathbf x=R(\mathbf x-\mathbf p)+\mathbf p+\mathbf t_\parallel .
$$

The element is drawn through $\mathbf p$. The rotation slider rotates about the real axis, and the translation slider moves only by $\mathbf t_\parallel$; it is hidden when there is none. Labels show "screw (…)" or "glide (…)" with the intrinsic vector in reduced coordinates. Rotations are labelled $C_n^{+}$ / $C_n^{-}$ with their sense relative to the printed axis.

### 8.2 What the arrows mean

The mode $\mathbf e$ is first symmetry-adapted to the selected operation (§6.2). All arrows then use this same mode. Before the fix, the moving arrows used the original mode and the ghosts the adapted one, so for degenerate modes they could never match.

* **Moving arrows:** $R\,\mathbf u_i$ at a fixed moment of the oscillation, carried along by the operation.
* **Initial ghosts:** $\mathbf u_i$ at the original sites.
* **Final ghosts:** $\lambda\,\mathbf u_j$ at the image sites, where $j$ is the atom on which $i$ lands.

$D(g)\mathbf e=\lambda\mathbf e$ means exactly $R\,\mathbf u_i=\lambda\,\mathbf u_j$. So at the end of the animation **the moved arrows land on the final ghosts**. The browser test checks this for every operation of graphene at Γ and at K, and of silicon on Γ–X. The panel does not print $\lambda$ itself; the PAM of the selected mode is shown by the Properties colouring of the band plot.

How to read $\lambda$ physically: $\lambda=e^{-i\varphi}$ means the rotated pattern equals the original pattern **a fraction $\varphi/2\pi$ of a period later**. For a mode with PAM $m$ under a pure $C_n$, rotating the crystal by $2\pi/n$ is the same as waiting $m/n$ of a period. This is the most direct visual meaning of pseudo-angular momentum.

---

## 9. Validation

| Test | Checks |
|---|---|
| circular atom (JS + Python) | $\mathbf J=(0,0,1)$; $\lambda=e^{-i\pi/2}$ under $C_4$; $m=+1$ |
| Cartesian helicity (JS + Python) | hexagonal cell, reduced $\mathbf q\neq$ Cartesian direction |
| displacement detection (JS) | diatomic chain stored as $\mathbf e/\sqrt m$ is recognised and converted |
| graphene K and Γ (JS + Python) | multiset of $m$, pairing of $m$ with the sign of $J_z$, order $n$ along the path, frequencies unchanged |
| silicon (JS + Python) | convention B detected; PAM defined everywhere on the $4_1$ segment; in Python, convention A leaks and B does not |
| eigenphase collision (JS) | diagonalisation stays exact when two phases collide |
| browser (`physcheck`) | animation rotates with the sign of $J$; moved arrows equal final ghosts for every operation (graphene Γ and K, Si, Al₄Li₄O₈) |

The JavaScript (sparse operator, Jacobi diagonalisation) and the Python reference (dense matrices, `numpy.linalg`) are independent implementations, and they give the same numbers.

---

## 10. Limitations and open points

* **Performance.** The property calculation scales roughly as $N^2$ per $\mathbf q$, because of the atom matching in $D(g)$. It takes about 0.25 s for 16 atoms and up to about 30 s for 144 atoms × 189 $\mathbf q$-points. For phonondb files that store force constants, the browser first solves the eigenproblem (upstream code), which took about 5 min for 144 atoms in Node. Both run on the main thread; moving them to a Web Worker, and computing lazily, is the next step.
* **spglib buffer.** The operation buffers are sized from the cell, 48 × (number of atoms) operations, so supercells and conventional cells (e.g. 384 operations for a 2×2×2 Si supercell) are handled. If spglib still returns no operations, a console warning gives spglib's error message. The WASM is rebuilt with `npm run build:wasm` (emscripten).
* **Magnetic moments** of phonons are not computed in the browser. The options were removed from the menu.
* **Supercell ghosts.** Atoms whose image falls outside the drawn supercell have no final ghost.
* **Undefined PAM** (grey) is expected on low-symmetry lines. It also appears wherever the input data break the symmetry by more than the tolerances above.
* `nature_paper_chirality.py` is third-party code without a licence. It is kept as a reference for the sign convention only.

---

## 11. References (verify page numbers before citing)

* L. Zhang and Q. Niu, *Angular momentum of phonons and the Einstein–de Haas effect*, Phys. Rev. Lett. **112**, 085503 (2014). Phonon angular momentum.
* L. Zhang and Q. Niu, *Chiral phonons at high-symmetry points in monolayer hexagonal lattices*, Phys. Rev. Lett. **115**, 115502 (2015). PAM, spin and orbital parts.
* H. Zhu *et al.*, *Observation of chiral phonons*, Science **359**, 579 (2018). Experimental chiral phonons in WSe₂.
* K. Ishito *et al.*, *Truly chiral phonons in α-HgS*, Nat. Phys. **19**, 35 (2023). Chiral phonons along screw axes.
* A. A. Maradudin and S. H. Vosko, *Symmetry properties of the normal vibrations of a crystal*, Rev. Mod. Phys. **40**, 1 (1968). Representation of space groups on phonons.
* A. Togo and I. Tanaka, *First principles phonon calculations in materials science*, Scr. Mater. **108**, 1 (2015) (phonopy; its documentation describes the eigenvector phase convention). spglib: A. Togo *et al.*
