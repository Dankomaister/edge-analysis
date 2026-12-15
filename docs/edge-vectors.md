# Graphene lattice vectors, SWCNT edge configurations and tube chirality

The **edge configuration** of a single-walled carbon nanotube (SWCNT) is the cyclic sequence of directed graphene lattice vectors around its rim. The **tube chirality** $(n,m)$ gives the coordinates of their sum in the graphene lattice basis. Different sequences can have the same sum.

## 1. Graphene lattice vectors

In the graphene plane, the $x$-axis lies along a zigzag direction and the $z$-axis points out of the plane. Viewed from $+z$, the vector labels increase clockwise from $+x$ in steps of $60^\circ$.

Graphene consists of two interpenetrating triangular sublattices. If $\ell_{\mathrm{CC}}$ is the nearest-neighbor carbon–carbon distance, the distance between nearest sites on the same sublattice is the lattice constant

$$
a=\sqrt{3}\,\ell_{\mathrm{CC}}.
$$

The six shortest nonzero lattice translations are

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

For a fixed lattice basis and direction around the tube, let $L$ be the number of lattice vectors in one complete circuit of the rim. The edge configuration is the ordered cyclic sequence

$$
\mathcal E=(\mathbf a_{s_0},\mathbf a_{s_1},\ldots,\mathbf a_{s_{L-1}}),
\qquad s_j\in\{0,1,2,3,4,5\}.
$$

Equivalently, the sequence of labels $S=(s_0,s_1,\ldots,s_{L-1})$ specifies $\mathcal E$. For example, `00101` denotes $(\mathbf a_0,\mathbf a_0,\mathbf a_1,\mathbf a_0,\mathbf a_1)$.

The rim has no distinguished starting point. Two sequences of length $L$ represent the same oriented edge configuration if and only if they differ by a cyclic shift,

$$
S\sim S'
\quad\Longleftrightarrow\quad
\exists\,k\in\{0,\ldots,L-1\}\ \text{such that}\
s'_j=s_{(j+k)\bmod L}\quad\text{for all }j.
$$

Thus `00101` and `10100` represent the same configuration. A cyclic shift preserves the full length $L$, even when a shorter pattern repeats around the rim.

Let $n_i$ denote the number of occurrences of $\mathbf a_i$ in one circuit. Then

$$
n_i=\#\{j\in\{0,\ldots,L-1\}:s_j=i\},
\qquad
L=\sum_{i=0}^{5}n_i.
$$

The six counts specify the multiplicity of each direction. They generally leave the cyclic order undetermined.

## 3. Tube chirality

On the cylinder, one circuit returns to the starting point. On the unrolled graphene sheet, its endpoints are two periodic copies of the same point. Their separation is the **chiral vector** $\mathbf C_h$,

$$
\mathbf C_h
=\sum_{j=0}^{L-1}\mathbf a_{s_j}
=\sum_{i=0}^{5}n_i\mathbf a_i.
$$

The tube chiral indices $(n,m)$ are defined by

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

### Circumference and chiral angle

The Cartesian components of the chiral vector are

$$
\mathbf C_h=\frac{a}{2}\left(2n+m,-\sqrt{3}\,m\right).
$$

The ideal circumference and diameter are

$$
\lVert\mathbf C_h\rVert=a\sqrt{n^2+nm+m^2},
\qquad
d=\frac{\lVert\mathbf C_h\rVert}{\pi}.
$$

The chiral angle measured clockwise from $+x$ is

$$
\theta=\operatorname{atan2}(-C_{h,y},C_{h,x})
=\operatorname{atan2}(\sqrt{3}\,m,2n+m).
$$

In the conventional sector $n\ge m\ge0$ with $n>0$, the angle ranges from $0^\circ$ for a zigzag tube $(n,0)$ to $30^\circ$ for an armchair tube $(n,n)$. The [trajectory analysis](method.md#encoding-the-rim) preserves handedness by choosing $n>0$ and $m\ge 0$ through rotations alone. Its angle can therefore exceed $30^\circ$ when $m>n$.

## 4. Different edge configurations of a $(6,5)$ tube

| Edge sequence $S$ | $L$ | Counts $(n_0,n_1,n_2,n_3,n_4,n_5)$ | Tube chirality $(n,m)$ |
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

The fourth uses all six directions and gives $n=6-1-1+2=6$ and $m=7+1-1-2=5$. All four configurations have the same chiral vector, circumference $a\sqrt{91}$ and chiral angle $\theta\approx26.996^\circ$.

The lattice sum exists for any digit word. Decoding [boundary atoms](method.md#from-steps-to-atoms) also requires positive exposed runs and zero net turn. The last word has two turns with zero exposed sides, so the atom decoder rejects it.
