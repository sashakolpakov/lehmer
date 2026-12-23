# A binary grid with arbitrary local bit prescriptions

## A progression inside the sumset after fixing digits

Use the two finite tests, the degree $r\le d$ and log measure $H$ of the [translated grid theorem](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-grid-inside-a-translate-of-the-binary-sums). Thus the binary sums $`A_m`$ use positions $0,\ldots,m-1$ at $x$ modulo $p$, with $m=d^2$ and $p$ of $d^3$ bits.

**Theorem.** Suppose $`0<H\le10^{-6}`$ and $d$ is sufficiently large. There is a length $b\ll r\ln(2r)/H$. For every integer $1\le R\le 2^{\lfloor d^2/2\rfloor}$ there are a center $y$ and a set $W$ of residues containing zero with

~~~math
                 \ln |W|\ge mH-r\ln R-O(r\ln(2d)).
~~~

Every target

~~~math
 \boxed{\displaystyle
       y+\sum_{w\in W}\sum_{i=0}^{r-1}a_{w,i}x^iw,\qquad
       a_{w,i}\in\mathbb Z,\quad \sum_{w,i}|a_{w,i}|\le R}              \tag{1}
~~~

belongs to $`A_m`$ even if one prescribes arbitrary bits on **any** set $F$ meeting each interval of length $b$ in at most $10^{-6}/H$ sites. Both $F$ and the pattern can be chosen after specifying the target.

For example one may prescribe any $\lfloor10^{-6}/H\rfloor$ bits anywhere. Alternatively, in each consecutive disjoint block of $2b$ sites, select that many positions among the first $b$ sites. No interval of length $b$ then meets two selected groups. This allows at least $c m/(r\ln(2r))$ prescriptions in all, since $b=o(m)$ uniformly by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). In particular every target has at least $2^{c m/(r\ln(2r))}$ representations. The same center and step set work for all choices.

## Choosing the polynomial for rounding

We give details of the choice because the small parameter governing the allowed prescriptions has to be proportional to $H$. Take

~~~math
       \lambda=2H,\qquad L=\ln(2r),\qquad M=\lceil C_0rL/H\rceil
~~~

for a sufficiently large absolute $`C_0`$. We use [the minimization in (5)–(7)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) with these parameters. Here $`T_Q(v)`$ denotes the lattice of integral multiples of $Q$ of degree less than $v$, with covolume in its span. We obtain monic polynomials $Q=P A$ and $A$ with unit constant terms, $k=\deg Q$, and $`M\le j<2M`$ such that

~~~math
 \begin{aligned}
    &\det U\ge e^{-\lambda t}
     &&\text{for every rank-}t\text{ sublattice of }T_Q(j)^\vee,
    \\ &\ln(\det T_Q(j+1)/\det T_Q(j))\le\lambda ,
       && kH\ll rL .
 \end{aligned}                                                        \tag{2}
~~~

There is a nonzero integral polynomial $G$ with

~~~math
    A\mid G,\qquad P\nmid G,\qquad \deg G\lt k,\qquad\ln\|G\|_1\ll L.       \tag{3}
~~~

Indeed the estimate at widths $M$ through $2M+1$ for the log determinant of the shifts of $P$ above their linear term is $`O((1+\ln C_0)rL)`$ since $\ln(1/H)=O(L)$. By (5) in that argument every minimizing codimension is at most $`r+O((1+\ln C_0)rL/H)`$. Thus the codimensions are still at most any required small fixed fraction of $M$ by choosing $`C_0`$ large. The tie of consecutive codimensions gives $Q$ and (2), with both estimates persisting to every greater width as there. For $v=j-k$, the same comparison (6) gives

~~~math
   E_Q(v)+v\ln M(A)+H(k-r)\ll(1+\ln C_0)rL,
~~~

where $`E_Q(v)=\ln\det T_Q(v+k)-v\ln M(Q)`$ and $M(A),M(Q)$ denote Mahler measures. In particular $`\ln M(A)<H`$. In (7) of the linked argument one needs $v$ to exceed a fixed multiple of $k$, achieved by the same choice of $`C_0`$. To check the degree term in that estimate, in fact $k\ll rL$. The $k$ shifts of $Q$ at width $2k$ form two triangular blocks, each of absolute determinant one by the unit endpoints. The sum of their Gram matrices has determinant at least $2^k$ by log concavity. Thus $`E_Q(v)\ge E_Q(k)\ge k((\ln 2)/2-\ln M(Q))\gg k`$. It follows that $`E_A(r)\ll rL`$, so the first $r$ shifts of $A$ span an integral lattice of log covolume $O(rL)$. Minkowski in this rank gives a nonzero element $G$ of Euclidean norm $\exp(O(L))$, still with coefficient one-norm $\exp(O(L))$ since $\ln k\ll L$. As $P\nmid A$ and $`\deg(G/A)<r`$, this proves (3).

Set $b=2j+1$. For each $i$ write $`v_i`$ for the column of $X^i$ modulo $Q$ in the power basis and $`V_S`$ for the matrix of columns at sites $S$. Let $`G_S=V_S V_S^{\mathsf T}`$, using the subscript to distinguish a matrix from the polynomial $G$. For $S$ an interval of length at least $b$, the [leverage argument](a-central-ellipsoid-of-binary-differences-by-opposite-fourier-slices.md#the-sum-of-the-section-maxima) gives

~~~math
          v_i^{\mathsf T}G_S^{-1}v_i\le 1-e^{-2\lambda}\le4H
                          \qquad(i\in S).
~~~

If $i$ is instead the next site at either end of $S$, then

~~~math
          v_i^{\mathsf T}G_S^{-1}v_i\le e^{2\lambda}-1\le5H.
~~~

For the latter bound take the determinant ratio on adjoining the site. The ratios are the same at either end since translation is unimodular in the power basis.

## Deleting the prescribed sites

Put $a=10^{-6}/H$. Let $F$ meet every interval of length $b$ in at most $a$ sites. For any interval $S$ of length at least $b$, partition it into intervals of lengths from $b$ to $2b-1$. Each part $B$ has at most $2a$ prescribed sites. Since $`v_iv_i^{\mathsf T}\preceq4H G_B`$ for $i\in B$, summing over parts gives

~~~math
                G_{S\setminus F}\succeq(1-8\cdot10^{-6})G_S .          \tag{4}
~~~

In particular the two inverse bounds above remain valid with right side $10H$ using $`G_{S\setminus F}`$.

Write $`L_S=\ker V_S\cap\mathbb Z^S`$. For each interval $I$ of length $b$, let $J=I\cap F$, $`f=|J|`$ and $`L=L_I`$. We claim that

~~~math
   \begin{aligned}
          V_{I\setminus F}\mathbb Z^{I\setminus F}&=\mathbb Z^k,
          \\ \det U &\ge e^{-2H(s+f)}
          \quad (U\subseteq L_{I\setminus F}^{\vee},
                         \ \mathop{\mathrm{rank}} U=s).
   \end{aligned}                                                        \tag{5}
~~~

Embed shortened relations by zeros. The coordinate map $L\to\mathbb Z^J$ has full real rank by (4), since changes at $J$ can be canceled over the reals using the remaining columns. In $L^\vee$ its coordinate functionals are the orthogonal projections of the $`e_i`$ for $i\in J$ onto the span of $L$. Their lattice has determinant at most one by Hadamard. Its saturation has determinant at least $e^{-2Hf}$ by (2) at width $b$. Therefore the index is at most $`e^{2Hf}<2`$, so these functionals are part of an integral dual basis. The coordinate map is onto. Any integral preimage on $I$ can thus be cleared at the sites $J$ by a relation, proving the first line of (5).

The kernel of the coordinate map is the primitive sublattice $`L_{I\setminus F}`$. Extend the integral functionals in a basis of $U$ to integral functionals on $L$, and adjoin the $f$ coordinate functionals. The resulting rank-$`(s+f)`$ lattice in $L^\vee$ has determinant at most $\det U$. Indeed projection perpendicular to the coordinate functionals restricts each extension to the original kernel, and the coordinate determinant is at most one. Apply (2) to get the second line.

## The covering estimate after deletion

Write $`S_0=\{0,\ldots,m-1\}`$. We use the [nested lattice version of the oblique cube bound](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#selecting-directions-using-rank-increases) for $`L_{S_0\setminus F}`$ with parameter $10^{-5}$. For any rank-$`h`$ orthogonal projection onto a subspace of its real span choose a length-$`b`$ interval $I$ on which the sum of the diagonal entries, using zero entries at deleted sites, is at most $2hb/m$. Such an interval exists by averaging. Thus the initial relation span on $I\setminus F$ has projection trace $o(h)$. Its dual determinant condition follows from (5), since $2H(s+f)\le 4\cdot10^{-6}s$ for $s\ge1$.

Grow $I$ by adjoining neighbors, skipping the prescribed sites. On adding a free site $i$ to the current interval $S$, a relation with entry one there exists by (5), since we still have the original retained columns. This gives a primitive extension by one generator. Its orthogonalization has squared length

~~~math
              1+v_i^{\mathsf T} G_{S\setminus F}^{-1}v_i
                         \le 1+10H\le e^{2\cdot10^{-5}} .
~~~

Indeed the correction on the older sites is the minimum norm real solution with image $`-v_i`$. The normalized increment has coordinate at least $e^{-10^{-5}}$ at $i$. These are the required hypotheses. Thus the covering radius of the shortened relation lattice in the ambient sup norm is at most $1.47$, uniformly in $F$.

## Keeping one center for every prescription

Put $`V=V_{S_0}`$. Choose an integral center $`y_Q`$ within $V[-0.015,0.015]^m$ of $V\mathbf1/2$ by the [projected lattice estimate (7)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits). Thus each integral point of $`y_Q+V[-0.01,0.01]^m`$ has a real preimage within $0.025$ of $\mathbf1/2$ in sup norm.

Partition $`S_0`$ into blocks $B$ as in (4). Change the coefficients at $F$ to their prescribed values. If the output change on a block is $`u_B`$, compensate on the remaining sites of that block by adding

~~~math
                 -V_{B\setminus F}^{\mathsf T}G_{B\setminus F}^{-1}u_B .
~~~

Each entry has magnitude at most $2a\cdot10H=2\cdot10^{-5}$ by Cauchy–Schwarz, the bound following (4), and the fact that each prescribed site changes by less than one. This keeps the total output fixed. Subtracting the prescribed contributions leaves an integral target with a real preimage on the remaining sites within $0.026$ of the half vector. By (5) it also has an integral preimage. Subtract a relation from the latter so it is within $1.47$ of the real one. Each remaining coordinate is an integer within $1.496$ of $1/2$, hence zero or one.

Finally use the [simultaneous step construction (9)](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations) with (3) and $\epsilon=0.01$. The bounds $kH\ll r\ln(2r)$ and $`\ln\|G\|_1\ll\ln(2r)`$ give the claimed count, and the same norm test preserves the steps modulo $p$. All prescribed words are actual binary preimages before passing to the factor $P$ or reducing modulo $p$, so each pattern survives both maps. This proves (1).
