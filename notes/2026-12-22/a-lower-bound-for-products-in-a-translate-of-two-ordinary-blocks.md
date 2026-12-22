# A lower bound for products in a translate of two ordinary blocks

Use the [product concentration experiment](higher-moments-of-the-product-multiplicity-at-a-decrease.md#a-sharp-concentration-bound-at-the-original-prime). For a multiplier $x$ at a prime $p$ put

~~~math
       B=\sum_{i=0}^{n-1}\{0,x^i\},\quad C=B+x^nB,\quad
       S=\ln|B|,\quad Q=2S-\ln|C|,\quad L=\ln(n/S).
~~~

For independent $a,b$ uniform on the distinct values in $B$, write

~~~math
   \Pi=\max_{u,v,z\in\mathbb F_p}
            \Pr\big((a-u)(b-v)\in z+C\big).
~~~

The target is a translate of the actual binary set, with no change of scale or increase of its alphabet.

## The convolution estimate

Take the selected widths and all their minimizing pairs from [the higher moment bound (1)–(4)](higher-moments-of-the-product-multiplicity-at-a-decrease.md#which-widths-are-used) under failure of uniform exponential growth. In particular $n=2^j$, $p$ has bit length $n$, $s=S/n\to0$, and $Q\to\infty$. Take the native lift $\alpha$ from that selection. Let $F$ be the primitive positive-leading gcd of the greatest-rank minimizing lattice at threshold $\ln\sqrt2$ on the first $n$ powers of $\alpha$. Write $f=\deg F$, $H=\ln M(F)$, and $`E_F(n)`$ for the log volume of the first $n$ coefficient shifts of $F$ less $nH$.

Use width $2n-1$ and let $U$ have orthonormal columns spanning the orthogonal complement of the fitting shifts of $F$. Put

~~~math
   D=\mathop{\mathrm{diag}}(1,2,\ldots,n-1,n,n-1,\ldots,2,1),
   \qquad G=U^{\mathsf T}D U,\qquad \eta=\frac{\ln(2+L)}L.
~~~

Then

~~~math
  \boxed{\displaystyle
    \ln\Pi\ \ge\ -Q+E_F(n)-\tfrac12\ln\det G-O(\eta Q).}              \tag{1}
~~~

In particular $\ln\det G\le f\ln n$. If $`E_F(n)\ge (f/2)\ln n-o(Q)`$ on any subsequence, the [upper bound (3)](higher-moments-of-the-product-multiplicity-at-a-decrease.md#a-sharp-concentration-bound-at-the-original-prime) and (1) give

~~~math
                   \ln\Pi=-Q+o(Q).                                    \tag{2}
~~~

This matches the leading exponent for arbitrary targets of the same cardinality, now using only translates of $C$. A sufficient condition for (2) in terms of the support excess $X=S-nH$ is $X\ge (f/2)\ln n-o(Q)$, as verified below. These sufficient conditions are additional hypotheses. We do not know that they occur along the selected widths.

The argument uses two independent bounded-digit words chosen with a second moment bound in every direction. The entries of their coefficient convolution can be large. Its projection has a volume bound with the exact diagonal $D$ of convolution multiplicities. Translations transfer the count to ordinary binary inputs and targets.

## A finite inequality

For an integer kernel $\Lambda\subseteq\mathbb Z^n$ use

~~~math
       W=\min_{M\subseteq\Lambda}
           \left(\ln\det M+(n-\mathop{\mathrm{rank}}M)\ln\sqrt2\right)
~~~

with covolumes in the spans and $\det 0=1$. Assume that distinct classes modulo $\Lambda$ on the digits $[-32,31]$ have distinct readings at $x$, and that equivalent words have equal readings. One may always use the modular kernel itself.

In width $2n-1$ take any primitive sublattice $N$ of $\mathbb Z^{2n-1}$ contained in the modular kernel. In this section let $U$ have orthonormal columns spanning its orthogonal complement of dimension $r$, and put $G=U^{\mathsf T}DU$. Write $64B$ for a sum of 64 copies. At every input, for $n\ge2$,

~~~math
  \boxed{\displaystyle
   \ln\Pi\ge -Q+2W-\ln\det N-\tfrac12\ln\det G
                  -2\ln\frac{|64B|}{|B|}-O(r+\ln n).}                \tag{3}
~~~

To see this, use the [representative law (5)](../2026-12-21/a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#distinct-representatives-with-a-simultaneous-matrix-bound) for $\Lambda$. There is a random integer word $A$ with digits in $[-32,31]$, giving probability at most $e^{-W}$ to any class, such that $\mathbb E AA^{\mathsf T}\preceq 2000^2 I$. Indeed if the minimizer at $\ln 8$ has codimension $k$, the log number used in that law is its log determinant plus $0.65k$, at least $W$ by testing this same lattice at $\ln\sqrt2$.

Take an independent copy $A'$ and let $`V=A*A'`$ be the ordinary coefficient convolution. The second moment matrix of the tensor product is the tensor product of the second moment matrices. The summation matrix from pairs of indices to their sum has orthogonal rows, of squared lengths given by $D$. Hence

~~~math
       \mathbb E VV^{\mathsf T}\preceq 2000^4 D,\qquad
       \mathbb E\|G^{-1/2}U^{\mathsf T} V\|_2^2\le 2000^4 r.
~~~

At least half the probability has squared norm at most $2\cdot2000^4 r$. Thus there are at least $e^{2W}/2$ different ordered pairs of readings $(y,y')$ with a witnessing convolution of this size. Choose one witness per pair. Denote the set of such pairs by $\mathcal A$ and the binary sums in width $2n-1$ by $C'$, so $C'\subset C$ and $`|C'|\ge|C|/2`$.

Put $`Z=\{yy'-c:(y,y')\in\mathcal A,\ c\in C'\}`$. Every binary coefficient vector $v$ of width $2n-1$ satisfies

~~~math
   \|G^{-1/2}U^{\mathsf T}v\|_2^2
          \le v^{\mathsf T}D^{-1}v\le 2(1+\ln n).
~~~

Indeed $G^{-1/2}U^{\mathsf T}D^{1/2}$ has orthonormal rows. Consequently every element of $Z$ is read by an integer word whose projected coordinate $w$ belongs to $U^{\mathsf T}\mathbb Z^{2n-1}$ with $`\|G^{-1/2}w\|_2^2\ll r+\ln n`$. Different readings require different projected coordinates by primitivity of $N$. The projected lattice has covolume $1/\det N$ by completing a basis of $N$ to a unimodular basis.

For clarity, its centered Euclidean Voronoi cell has second moment at most $r/12$ under uniform measure. Projection of a uniform centered unit cube is uniform modulo the projected lattice, has second moment $r/12$, and nearest-point reduction only decreases the norm. At least half the cell therefore has squared norm at most $r/6$. Since $G\succeq I$, adding this part of the cell to the projected coordinates gives disjoint interiors inside $`\|G^{-1/2}w\|_2^2\ll r+\ln n`$. Comparison of volumes gives

~~~math
                 \ln|Z|\le \ln\det N+\tfrac12\ln\det G+O(r+\ln n).
~~~

For example the log volume of the ball after the coordinate change is at most $O(r)+(r/2)\ln(1+\ln(n)/r)=O(r+\ln n)$. Here $r\ge1$ since the modular kernel is proper and $N$ is primitive.

Finally for each pair in $\mathcal A$, each $(a,b)\in B^2$, and each $c\in C'$, take

~~~math
                    u=a-y,\qquad v=b-y',\qquad z=yy'-c .
~~~

The first two coordinates each lie in one fixed translate of $64B$ by the digit range, and $z\in Z$. For fixed $(u,v,z)$ and $(a,b)$ all the data are recovered. Averaging over the triples proves

~~~math
        \Pi\ge \frac{|\mathcal A|\,|C'|}{|64B|^2 |Z|},
~~~

which gives (3).

## Applying the estimate at a decrease

Use the native kernel for $\Lambda$. By [the bounds (4) at the selected widths](higher-moments-of-the-product-multiplicity-at-a-decrease.md#which-widths-are-used), the degree $d$ and log measure $`H_0`$ of $\alpha$ satisfy $`d\ln(2n)+nH_0=o(n)`$. A nonzero native difference of two words with digits in $[-32,31]$ has log absolute norm at most $`d\ln(64n)+nH_0<\ln p`$, proving the required exactness. Use for $N$ the fitting shifts of $F$ in width $2n-1$. Since $F$ is monic and vanishes at $\alpha$, this is a primitive lattice of modular relations.

Write $k$ for the codimension at threshold $\ln\sqrt2$ in the original width. By [the two-block estimates (1) and (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept),

~~~math
             f\le k\ll X/L,\qquad E_F(n)\asymp X\ll Q.
~~~

The [shift span argument following (9)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) gives

~~~math
               W\ge nH+E_F(n-f)-O(k).
~~~

The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_F(2n)-E_F(n-f)\ll f+E_F(2n)/L\ll Q/L`$, since $\ln((n-f)/f)\gg L$ and the excess is subadditive. Therefore

~~~math
     2W-\ln\det N
       =2W-(2n-1-f)H-E_F(2n-1-f)
       \ge E_F(n)-O(Q/L).
~~~

Also $`\ln(|64B|/|B|)\ll\eta Q`$ by the [digit bound (2)](../2026-12-19/all-ideals-at-a-single-slow-binary-word.md#statement) at the unit ideal and reduction. The selected lower bound on $Q$ gives $\ln n=o(Q/L)$. Applying (3) proves (1).

For the claim involving $X$, the ordinary count is bounded above by the count of remainders modulo $F$. The [projected cube formula (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and Cauchy–Binet give

~~~math
            X\le E_F(n)+\tfrac12 f\ln(en/f)+O(f).
~~~

Indeed the projected unit cube has volume the sum of absolute maximal minors of a matrix with orthonormal rows, at most $\binom{n}{f}^{1/2}$ by Cauchy–Schwarz. If $X\ge(f/2)\ln n-o(Q)$ then $f\ll Q/\ln n$, so $f\ln(en/f)=o(Q)$. To see the latter, use monotonicity of $v\ln(en/v)$ up to $n$ and the selected lower bound $Q\gg n(\ln j)^3/j^4$ with $`j=\log_2 n`$. This proves the sufficient condition for (2).

## The remaining determinant when the roots are simple

For squarefree $F$ let $V$ have one row $(1,\gamma,\ldots,\gamma^{n-1})$ for each root $\gamma$. Put $`K=VV^*`$ and let $R$ be the correlation matrix obtained by normalizing each row of $V$ to unit norm before taking the Gram matrix. The entrywise square is denoted by $R^{\circ2}$. The estimate has the alternative form

~~~math
      \boxed{\displaystyle
       \ln\Pi\ge -Q-\tfrac12\ln|\mathop{\mathrm{disc}} F|
          -\tfrac12\ln\frac{\det(R^{\circ2})}{(\det R)^2}
          -O(\eta Q).}                                                 \tag{4}
~~~

Indeed if $V'$ uses the same rows in width $2n-1$, its row span is the complexification of the complement defining $U$. Hence

~~~math
      \det G=\frac{\det(V'D(V')^*)}{\det(V'(V')^*)}
             =\frac{\det(K^{\circ2})}{\det(V'(V')^*)}.
~~~

The second identity is the convolution formula on the powers. By the Vandermonde change from remainders in the power basis to evaluations,
$`\det(V'(V')^*)=|\mathop{\mathrm{disc}} F|(\det N)^2`$ and
$`\tfrac12\ln\det K=\tfrac12\ln|\mathop{\mathrm{disc}} F|+(n-f)H+E_F(n-f)`$.
Insert these identities into (3) and use $`W\ge (n-f)H+E_F(n-f)-O(k)`$. The diagonal factors cancel in $\det(K^{\circ2})/(\det K)^2$, giving (4).

The determinant ratio is at least one. In fact $R^{\circ2}$ is the Gram matrix of the tensors of each unit row with itself. The distance of one such tensor from the span of the earlier ones is at least the distance of the original row from the earlier rows, by projecting off the latter span on just the first tensor factor. Thus $\det(R^{\circ2})\ge\det R$, while $\det R\le1$. This explains why (4) alone cannot force an improvement past the leading exponent in (2).
