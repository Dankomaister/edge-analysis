# Graphene lattice vectors, edge configurations and chiral indices

[Illustrated guide](guide/SWCNT-edge-analysis.pdf) · [Analysis method](method.md) · [Edge report](output-formats.md#edge-report)

A single-walled carbon nanotube (SWCNT) has a **rim** of exposed carbon bonds at its open end. Each time the path along the rim changes face, take one step between the centers of the two hexagons. The ordered lattice vector labels form the **edge configuration**. The vectors sum to the **chiral vector** $\mathbf C_h$. Its coordinates in the graphene lattice basis are the **chiral indices** $(n,m)$. Different edge configurations can have the same chiral indices.

## 1. Graphene lattice vectors

In the graphene plane, the $x$-axis lies along a zigzag direction and the $z$-axis points out of the plane. Viewed from $+z$, the vector labels increase clockwise from $+x$ in steps of $60^\circ$.

Graphene consists of two interpenetrating triangular sublattices. For an ideal carbon–carbon bond length $\ell_{\mathrm{CC}}$, the distance between neighboring hexagon centers equals the nearest-neighbor distance within one sublattice. This is the lattice constant

$$
a=\sqrt{3}\,\ell_{\mathrm{CC}}.
$$

The six shortest nonzero graphene lattice vectors are

$$
\mathbf a_i=a\,\hat{\mathbf a}_i,\qquad
\hat{\mathbf a}_i=
\left(\cos\frac{i\pi}{3},-\sin\frac{i\pi}{3}\right),
\qquad i\in\{0,1,2,3,4,5\}.
$$

The primitive vectors $\mathbf a_0$ and $\mathbf a_1$ form a basis with an angle of $60^\circ$ between them. Each vector has integer coordinates $(u_i,v_i)$ in this basis,

$$
\mathbf a_i=u_i\mathbf a_0+v_i\mathbf a_1.
$$

| Vector | Cartesian unit direction $\hat{\mathbf a}_i$ | Lattice coordinates $(u_i,v_i)$ |
|---|---|---|
| $\mathbf a_0$ | $(1,0)$ | $(1,0)$ |
| $\mathbf a_1$ | $(1/2,-\sqrt{3}/2)$ | $(0,1)$ |
| $\mathbf a_2$ | $(-1/2,-\sqrt{3}/2)$ | $(-1,1)$ |
| $\mathbf a_3$ | $(-1,0)$ | $(-1,0)$ |
| $\mathbf a_4$ | $(-1/2,\sqrt{3}/2)$ | $(0,-1)$ |
| $\mathbf a_5$ | $(1/2,\sqrt{3}/2)$ | $(1,-1)$ |

In particular, $\mathbf a_2=\mathbf a_1-\mathbf a_0$ and $\mathbf a_{i+3}=-\mathbf a_i$ for $i=0,1,2$.

## 2. Edge configuration

For a fixed basis and traversal direction, let $L$ be the number of steps in one circuit of the rim. Each step enters a hexagon and starts a [run of exposed sides](method.md#from-turns-to-chiral-indices). Let $s_j$ be the label of the incoming lattice vector at step $j$. The cyclic sequence of lattice vectors is

$$
\mathcal E=(\mathbf a_{s_0},\mathbf a_{s_1},\ldots,\mathbf a_{s_{L-1}}),
\qquad s_j\in\{0,1,2,3,4,5\}.
$$

The **edge configuration** $S=(s_0,s_1,\ldots,s_{L-1})$ specifies $\mathcal E$. For example, `00101` denotes $(\mathbf a_0,\mathbf a_0,\mathbf a_1,\mathbf a_0,\mathbf a_1)$.

The rim has no distinguished starting point. Two sequences of length $L$ represent the same oriented edge configuration if and only if they differ by a cyclic shift,

$$
S\sim S'
\quad\Longleftrightarrow\quad
\exists\,k\in\{0,\ldots,L-1\}\ \text{such that}\
s'_j=s_{(j+k)\bmod L}\quad\text{for all }j.
$$

Thus `00101` and `10100` represent the same oriented edge configuration. The **canonical cut** starts the sequence at its smallest cyclic shift in dictionary order, here `00101`. It preserves all $L$ steps, including repetitions.

Let $n_i$ denote the number of occurrences of $\mathbf a_i$ in one circuit. Then

$$
n_i=\#\{j\in\{0,\ldots,L-1\}:s_j=i\},
\qquad
L=\sum_{i=0}^{5}n_i.
$$

The six counts give the number of steps in each direction. They generally leave the cyclic order undetermined.

The **edge length** of an accepted rim counts outer edge atoms and equals $L$. The complete rim contains $L$ inner atoms and $L$ outer atoms. The [outer motif string](method.md#from-steps-to-atoms) uses one letter for each zigzag site, armchair pair or protruding hexagon. An armchair pair contributes two atoms to the edge length and one letter to the string.

## 3. Chiral indices

On the cylinder, one circuit returns to the starting point. On the unrolled graphene sheet, its endpoints are two periodic copies of the same point. Their separation is the **chiral vector** $\mathbf C_h$,

$$
\mathbf C_h
=\sum_{j=0}^{L-1}\mathbf a_{s_j}
=\sum_{i=0}^{5}n_i\mathbf a_i.
$$

The chiral indices $(n,m)$ are defined by

$$
\mathbf C_h=n\mathbf a_0+m\mathbf a_1.
$$

Substitution of the lattice coordinates from Section 1 gives

$$
\begin{aligned}
\mathbf C_h
&=(n_0-n_3)\mathbf a_0+(n_1-n_4)\mathbf a_1
  +(n_2-n_5)(\mathbf a_1-\mathbf a_0)\\
&=(n_0-n_2-n_3+n_5)\mathbf a_0
  +(n_1+n_2-n_4-n_5)\mathbf a_1.
\end{aligned}
$$

Therefore,

$$
\boxed{
\begin{aligned}
n &= n_0-n_2-n_3+n_5,\\
m &= n_1+n_2-n_4-n_5.
\end{aligned}}
$$

Adding the two equations yields

$$
L-(n+m)=n_2+2n_3+2n_4+n_5.
$$

Since all counts are nonnegative, $L\ge n+m$. Equality holds precisely when the configuration contains only $\mathbf a_0$ and $\mathbf a_1$ in the chosen basis.

### The guide's $(8,8)$ nanotube

In frame 586, the edge configuration `00100101010021101` has counts $(9,7,1,0,0,0)$. Its 17 steps give

$$
\mathbf C_h=9\mathbf a_0+7\mathbf a_1+\mathbf a_2
=8\mathbf a_0+8\mathbf a_1.
$$

The extra step comes from $\mathbf a_0+\mathbf a_2=\mathbf a_1$. The edge length is 17 and the chiral indices are $(8,8)$.

### Circumference and chiral angle

The Cartesian components of the chiral vector are

$$
\mathbf C_h=\frac{a}{2}\left(2n+m,-\sqrt{3}\,m\right).
$$

The ideal circumference and diameter are

$$
C=\lVert\mathbf C_h\rVert=a\sqrt{n^2+nm+m^2},
\qquad
d=\frac{C}{\pi}.
$$

The chiral angle measured clockwise from $+x$ is

$$
\theta=\operatorname{atan2}(-C_{h,y},C_{h,x})
=\operatorname{atan2}(\sqrt{3}\,m,2n+m).
$$

In the conventional sector $n\ge m\ge0$ with $n>0$, the angle ranges from $0^\circ$ for a zigzag tube $(n,0)$ to $30^\circ$ for an armchair tube $(n,n)$. The [trajectory analysis](method.md#encoding-the-rim) preserves handedness by choosing $n>0$ and $m\ge 0$ through rotations alone. Its angle can therefore exceed $30^\circ$ when $m>n$.

## 4. Lattice vector sequences with the same sum

| Lattice vector labels $S$ | Steps $L$ | Counts $(n_0,n_1,n_2,n_3,n_4,n_5)$ | Chiral indices $(n,m)$ |
|---|---:|---|---|
| `01010101010` | 11 | $(6,5,0,0,0,0)$ | $(6,5)$ |
| `00110010011` | 11 | $(6,5,0,0,0,0)$ | $(6,5)$ |
| `000012100011` | 12 | $(7,4,1,0,0,0)$ | $(6,5)$ |
| `001105113201101045` | 18 | $(6,7,1,1,1,2)$ | $(6,5)$ |

The first two configurations have identical counts but different cyclic orders. The third contains an additional step because $\mathbf a_0+\mathbf a_2=\mathbf a_1$. Its sum is

$$
7\mathbf a_0+4\mathbf a_1+\mathbf a_2
=6\mathbf a_0+5\mathbf a_1.
$$

The fourth uses all six directions and gives $n=6-1-1+2=6$ and $m=7+1-1-2=5$. All four sequences give the same chiral vector, ideal circumference $a\sqrt{91}$ and chiral angle $\theta\approx26.996^\circ$.

Every sequence of lattice vector labels has a sum. To recover [rim atoms](method.md#from-steps-to-atoms), the analyzer also requires a nonzero chiral vector, one to five exposed sides per run and zero net turn. In the last sequence, two turns give zero exposed sides. The atom decoder rejects it even though the sum gives $(6,5)$.
