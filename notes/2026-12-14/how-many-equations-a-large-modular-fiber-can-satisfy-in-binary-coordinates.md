# How many equations a large modular fiber can satisfy in binary coordinates

Encode $N=2^b$ consecutive positions by the $b$ binary digits of their exponents. A binary word becomes a multiaffine polynomial $W$ in $b$ variables. At the point $(x,x^2,\ldots,x^{2^{b-1}})$ it takes its original value $\sum_{j<N}\varepsilon_jx^j$ in $\mathbb F_p$.

A fixed class of $W$ on **any** irreducible torus variety of codimension at most $c$ contains at most a fraction $2^{-N/2^c}$ of the words. Here a class specifies $W$ as a function on the entire variety. If a fraction $\eta$ of a largest modular fiber is covered by $J$ such classes, the ordinary number of distinct modular sums satisfies

```math
                       Y_N(x)\ge \frac{\eta}{J}\,2^{N/2^c}.             \tag{1}
```

The varieties and classes can be chosen for the given prime, multiplier and fiber. The bound counts all the choices used to cover that fiber. A word's value at one point alone supplies no positive-dimensional variety on which its polynomial is prescribed. At the end is an example at the prescribed short width where three actual comparisons from the same largest fiber already cut out only three points.

## Which coordinates yield independent bits?

More generally, take radices $s_i\ge2$, $1\le i\le b$, with $N=\prod_i s_i$. Put $q_1=1$ and $q_i=\prod_{j<i}s_j$. An index $k<N$ has a unique expansion $k=\sum_i v_iq_i$, $0\le v_i<s_i$. Replace $T^k$ by $Z^v=\prod_i Z_i^{v_i}$ and evaluate at $Z_i=x^{q_i}$ to recover the ordinary power. Let the ground field be algebraically closed, in any characteristic. Write $Q_r$ for the product of the $r$ smallest radices, with $Q_0=1$.

An irreducible torus variety $V$ of dimension $r$ has a subset $I$ of $r$ algebraically independent coordinate functions: the coordinate functions generate its function field, so a maximal independent subset has size $r$. The $\prod_{i\in I}s_i$ monomials supported on these coordinates alone are linearly independent over the ground field. Fix the bits outside this set of monomials. Distinct choices of the remaining bits give different functions on $V$, since a nonzero coefficient difference is $1$ or $-1$ even in positive characteristic. Thus every specified formal value has probability at most

```math
                 2^{-M(V)},\qquad
  M(V)=\max_{I\,\mathrm{independent},\ |I|=r}\prod_{i\in I}s_i\ge Q_r.  \tag{2}
```

This estimate is sharp as a universal bound for a fixed choice of independent coordinates in the binary case $r=b$, where every word gives a different function on the full torus. For general varieties the bound can be strengthened if more restricted monomials are linearly independent. For a list of varieties $V_i$ with one specified class on each, the full-cube covered fraction is at most $\sum_i2^{-M(V_i)}$ by the union bound. A largest fiber has full-cube fraction at least $1/Y_N(x)$, which proves (1).

## What a bounded number of partial readings can force

Let $\mathcal A$ be any family of words of full-cube density $e^{-X}>0$, and fix an anchor $W_0\in\mathcal A$. If all $W-W_0$ vanish identically on a common irreducible $r$-dimensional variety, (2) gives $Q_r\ln2\le X$. In binary coordinates the common locus of all the anchored differences has dimension at most $\lfloor\log_2(X/\ln2)\rfloor$ whenever it is nonempty. If only a conditional fraction $\eta>0$ of the family has the specified formal value, replace $X$ by $X+\ln(1/\eta)$.

A small sample gives a quantitative version. Let $D=\sum_i(s_i-1)$ and draw $k\le b$ words independently and uniformly from $\mathcal A$, allowing repetition. With failure probability at most

```math
                  2e^X\sum_{j=0}^{k-1}D^j 2^{-Q_{b-j}},                \tag{3}
```

after each $j=1,\ldots,k$ comparisons with $W_0$ the common torus zero locus is empty or is pure of codimension $j$. This holds simultaneously over $\mathbb C$ and $\overline{\mathbb F}_p$ for a prescribed prime $p$. When $\mathcal A$ is a single modular fiber or a family inside one, the marked point belongs to the locus over $\overline{\mathbb F}_p$, so that locus is nonempty.

Indeed after $j$ successful cuts there are at most $D^j$ irreducible components, each of dimension $b-j$: intersecting a component properly with a polynomial of total degree at most $D$ multiplies its degree by at most $D$. This follows from projective Bézout on its closure, and discarding components outside the torus can only decrease the sum of degrees. On each surviving component the next difference vanishes identically with conditional probability at most $e^X2^{-Q_{b-j}}$ by (2) and independent sampling. Sum over components at the first failure, steps, and the two fields. [Affine Bézout inequality for a proper hypersurface cut](https://www.cs.princeton.edu/~zdvir/papers/Dvir08.pdf#page=7) · [Pairwise irreducibility in the binary-coordinate lift](../2026-12-13/what-one-large-binary-fiber-forces-on-the-common-factors-of-its-returns.md#an-encoding-in-which-all-common-polynomial-factors-can-be-excluded)

In particular suppose $\ln Y_N(x)=o(N)$ along any sequence with $N=2^b\to\infty$. Prescribe any $t$ further masks of the positions and record the modular subtotal on each mask. Inside a largest initial fiber there is a joint subfamily of density at least $Y_N(x)^{-(t+1)}$ in the full cube, since each subtotal ranges over at most $Y_N(x)$ values. This applies for fixed $t$ and more generally for $(t+1)\ln Y_N(x)=o(N)$. For that subfamily the right side of (3) tends to zero for every fixed $k$, and also for some $k\to\infty$ chosen sufficiently slowly by a diagonal argument. All the sampled words share all the prescribed readings. On the other hand, (1) gives exponential growth whenever $c$ is fixed, $J=e^{o(N)}$ and $\eta=e^{-o(N)}$. Establishing such coverage for unrestricted inputs remains open.

For a short width $a$ of arbitrary size, its first $N=2^{\lfloor\log_2 a\rfloor}$ positions give $a/2<N\le a$ and $Y_N\le Y_a$. To sample within a particular joint fiber on all $a$ sites, one can first fix the last $a-N$ bits at a choice whose conditional fiber density among the remaining bits is at least the original density, by averaging. All sampled differences are then supported on the first $N$ sites.

## A largest fiber with a zero-dimensional common locus

Take $p=2^{255}+196479$ and the root $x$ below of $T^3-T-1$. Both $p$ and $(p-1)/2$ are prime, and $x$ has order $p-1$. The schedule gives $n=\lceil\log_2p\rceil=256$, $a=\lfloor\log_2 n\rfloor=8$. There are 90 distinct ordinary sums. A largest fiber, containing ten words, consists of the masks

```math
                31,46,51,56,71,76,81,96,131,136.
```

The least significant bit of the mask refers to exponent zero. In the torus coordinates $(A,B,C)=(x,x^2,x^4)$, compare masks $46,51,96$ to anchor $56$. Their differences give the three equations

```math
               A+B-C=0,\qquad 1+A-AB=0,\qquad BC-AB-C=0.
```

In the torus the first two give $C=A+B$ and $B=(1+A)/A$. The third gives $C=A^2B$. Substitution yields $A^3=A+1$, $B=A^2$ and $C=A^4$, and these identities also imply the three equations. Hence the entire common torus locus consists of the three distinct conjugate points in characteristic zero and of the three corresponding points over $\overline{\mathbb F}_p$ (the cubic discriminant is $-23$). Every member of the fiber vanishes there after subtracting the anchor, since direct enumeration gives the same fiber at a root of the cubic over $\mathbb Q$. This example gives an eligible prime with maximal multiplicative order and a largest fiber whose complete set of comparisons determines a finite locus.

~~~gp
p=2^255+196479; q=(p-1)/2;
x0=41098398670765264791130750119909705779845372984071889677019806970351317860321;
if(!isprime(p) || !isprime(q),error("primes"));
z=Mod(x0,p); f=t^3-t-1; a=Mod(t,f);
if(z^3-z-1!=0 || z^q!=-1 || z^2==1,error("marked root or order"));
vs(x)=vector(256,i,sum(j=0,7,bittest(i-1,j)*x^j));
S=vs(z); T=vs(a); expected=[31,46,51,56,71,76,81,96,131,136];
if(#Set(S)!=90 || #Set(T)!=90,error("supports"));
if(select(i->S[i+1]==S[57],[0..255])!=expected || select(i->T[i+1]==T[57],[0..255])!=expected,error("anchor"));
if(vecmax(vector(256,i,sum(j=1,256,S[i]==S[j])))!=10,error("peak"));
~~~
