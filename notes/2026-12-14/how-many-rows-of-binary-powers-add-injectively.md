# How many rows of binary powers add injectively?

Let $b,k\ge1$. Put $S=S_k(x^b)$, the set of binary sums on $1,x^b,\ldots,x^{(k-1)b}$. Call a set of residues $`J\subseteq\{0,\ldots,b-1\}`$ independent here when addition from the product of the sets $x^jS$, $j\in J$, is injective. The digits within each row may themselves have collisions. Start with row zero and add any row preserving this property until the set is maximal. Write $m=|J|$ and $D=m(m+1)/2$.

If $x=\alpha$ is a nontorsion algebraic unit, either all $b$ rows were retained, or the following bounds hold:

```math
 b\ln M(\alpha)\le4D\ln(2km),\qquad
 [\mathbb Q(\alpha):\mathbb Q]\le3kD. \tag{1}
```

Here $M$ denotes ordinary Mahler measure. The field degree over $\mathbb Q(\alpha^b)$ can be arbitrary. In both alternatives one obtains

```math
 b\le 12\cdot 10^6 m^2\ln^4(2km),\qquad
 |S_{bk}(x)|\ge |S_k(x^b)|^m. \tag{2}
```

The same bounds (2) hold in $\mathbb F_p$ if $bk\ge2$, $`\mathop{\mathrm{ord}}_p(x)>2(bk)^2`$ and $\ln p>2bk\ln(2bk)$. These hypotheses hold at every sufficiently large prime of the original test with $bk\le\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$. In particular the number of independent rows is at least $\sqrt{b/(12\cdot10^6)}/\ln^2(2kb)$. When $k$ is fixed or grows polynomially with $b$, this retains at least a constant times $\sqrt b/\ln^2(2b)$ rows. The result counts simultaneous choices of actual row endpoints.

## Short formulas for all residue powers

Assume $m<b$, set $\beta=\alpha^b$, $K=\mathbb Q(\beta)$ and $e=[\mathbb Q(\alpha):K]$. Introduce one variable $Z_j$ for each $`j\in J\setminus\{0\}`$ and write $Z_0=1$. Put $`\mathbf z=(\alpha^j)_{j\in J\setminus\{0\}}`$. For every $i\notin J$, the failure to add row $i$ yields

```math
 \alpha^i=f_i(\beta,\mathbf z),\qquad
 f_i(Y,\mathbf Z)=\frac{L_i(Y,\mathbf Z)}{Q_i(Y)},\qquad
 L_i=\sum_{j\in J} A_{ij}(Y)Z_j .
```

Each $A_{ij}$ and $Q_i$ is a signed difference of two binary words, hence has degree less than $k$ and coefficient length at most $k$. In the colliding pair the two values in row $i$ must differ because addition on $J$ was injective. Thus $Q_i(\beta)\ne0$. For $i\in J$ use $f_i=Z_i$, $Q_i=1$. The selected values span $\mathbb Q(\alpha)$ over $K$: the formulas place the powers of exponents $0,\ldots,b-1$ in their span, and $\alpha^b\in K$. In particular $e\le m$.

For $0\le i,r<b$ let $s$ be the residue of $i+r$ modulo $b$ and $\nu=\lfloor(i+r)/b\rfloor$. The multiplication table of the powers gives a vanishing polynomial at $(\beta,\mathbf z)$ for each ordered pair,

```math
 E_{ir}=L_iL_rQ_s-Y^\nu L_s Q_iQ_r .
```

As polynomials in the $m-1$ variables $\mathbf Z$, these have degree at most two. Their combined coefficient lengths in all variables are at most $2m^2k^3$ and their degrees in $Y$ are at most $3k$. Let $C(Y)$ be the integer polynomial matrix with one row for each $E_{ir}$, using all $D$ monomials of degree at most two in $\mathbf Z$ as its columns, including the constant monomial.

## Full quadratic rank at the indeterminate

Over $K_0=\mathbb Q(Y)$, the rows of $C(Y)$ span the entire space of quadratics of degree at most two. To prove this, let $\mathcal L$ be a $K_0$-linear functional on that space which vanishes on all the rows. Put $w_r=\mathcal L(f_r)$. Since the denominators are nonzero in $K_0$,

```math
 \mathcal L(f_i f_r)=Y^\nu w_s .
```

The $b$ functions $f_i$ belong to the $m$-dimensional space of affine linear polynomials over $K_0$. Choose a nonzero dependence $\sum_{i=0}^{b-1} c_i f_i=0$ over $K_0$. Multiplying by $f_r$ and applying the functional yields $\sum_i c_i Y^{\lfloor(i+r)/b\rfloor} w_{(i+r)\bmod b}=0$ for every $r$.

Define the shift $T(w_0,\ldots,w_{b-1})=(w_1,\ldots,w_{b-1},Yw_0)$. Its minimal polynomial over $K_0$ is $t^b-Y$, since this polynomial annihilates the shift and is irreducible by Eisenstein at $Y$. The nonzero polynomial $\sum c_it^i$ has degree less than $b$, so its value at $T$ is invertible by the polynomial Bézout identity. The displayed equations imply $w=0$. It follows that $\mathcal L(f_i f_r)=0$ for all pairs, and these products include all the basis monomials because the selected $f_j$ are $1$ and the individual variables. This proves the claimed full rank. In particular some $D$ rows give a nonzero square determinant $H(Y)\in\mathbb Z[Y]$.

## Why the relative degree cancels

Over an algebraic closure of $K$ take the $e$ embeddings of $\mathbb Q(\alpha)$ fixing $K$. Each conjugate gives a vector of evaluations of the $D$ monomials at its own $\mathbf z$. All these vectors lie in the kernel at $Y=\beta$, by the same multiplication identities. They are linearly independent: their restrictions to the coordinates $1,Z_j$ are evaluations of a spanning set of $\mathbb Q(\alpha)$ over $K$. It contains a basis, whose embedding matrix is nonsingular by separability. Equivalently, the embedding matrix in the power basis is a Vandermonde matrix, and changing bases preserves its rank.

The square minor therefore has corank at least $e$ at $\beta$. By constant row operations over the algebraic closure, $e$ entire rows become divisible by $Y-\beta$. Thus $H$ vanishes at $\beta$ to order at least $e$, and the same holds at every rational conjugate of $\beta$. The monic integer minimal polynomial of $\beta$ raised to power $e$ divides $H$. Consequently

```math
 e[\mathbb Q(\beta):\mathbb Q]\le\deg H\le3kD,
 \qquad
 e\ln M(\beta)\le\ln\|H\|_1
 \le \ln\!\left(D!\,(2m^2k^3)^D\right)
 \le 4D\ln(2km).
```

The final bound uses $D\le m^2$. Since $e\ln M(\beta)=b\ln M(\alpha)$ by the absolute height identity, this proves (1).

For a nontorsion algebraic unit of degree $d$ one has $\ln M>10^{-5}/\ln^3(2d)$. For $d\ge3$ this follows from Voutier's lower bound $(\ln\ln d/\ln d)^3/4$ and $\ln\ln3>1/16$; a nontorsion quadratic unit has measure at least the golden ratio. Apply this with $d\le3kD$, so $\ln(2d)\le3\ln(2km)$. This proves (2) if $m<b$; if $m=b$, its numerical lower bound on $m$ holds directly. The count $|S|^m$ comes from the retained product itself. [Voutier, effective lower bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/74/1/108973/an-effective-lower-bound-for-the-height-of-algebraic-numbers)

## One common lift for all the row choices

Suppose $m<b$ at a finite-field mark in the stated range. A failed row yields a nonzero signed word vanishing at $x$, since the new row differs and its positions are disjoint from all retained rows. The word uses at most $bk$ sites and has degree less than $bk$. Remove its initial monomial and choose a monic irreducible factor $P$ vanishing at $x$ modulo $p$. Its roots are units and $M(P)\le\sqrt{bk}$ by Parseval and Jensen. It is nontorsion: if it were cyclotomic of index $t$ then $`\mathop{\mathrm{ord}}_p(x)\mid t\le2\varphi(t)^2\le2(bk)^2`$.

Choose a root $\alpha$ of $P$. For *any* signed binary difference $V$ on these positions, if $V(\alpha)\ne0$, the norm has absolute value at most $(bk)^{bk}(\sqrt{bk})^{bk}<p$. A modular zero would make this nonzero integer divisible by $p$. Algebraic zeros reduce to zeros at the mark. Therefore every binary endpoint partition inside the first $bk$ positions, including comparisons from different attempted row choices, agrees at $\alpha$ and $x$. The original maximal set $J$ remains maximal at the common lift, to which (1) and (2) apply.

For example, use $x=253$ modulo $311$, $b=7$ and $k=2$. Adding rows in increasing order retains $0,1,3$. All $4^3=64$ choices of their endpoints differ. Each of the other four rows fails when added to this set. The example checks the definition at small size; the lower estimate in (2) becomes informative asymptotically.

```python
p, x, b, k = 311, 253, 7, 2

def add(A, B):
    return {(a+c) % p for a in A for c in B}

row = {0}
for i in range(k):
    row = add(row, {0, pow(x, b*i, p)})
chosen = []
values = {0}
for i in range(b):
    enlarged = add(values, {pow(x, i, p)*s % p for s in row})
    if len(enlarged) == len(values)*len(row):
        chosen.append(i)
        values = enlarged
assert chosen == [0, 1, 3] and len(values) == len(row)**3 == 64
assert all(len(add(values, {pow(x, i, p)*s % p for s in row})) < 256
           for i in range(b) if i not in chosen)
```
