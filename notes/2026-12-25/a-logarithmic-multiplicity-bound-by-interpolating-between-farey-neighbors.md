# A logarithmic multiplicity bound by interpolating between Farey neighbors

## The bound in a prime cycle

Let $p>2^{n-1}$ be an odd prime and let $x$ have order at least $n$ modulo $p$. Let $S$ be the natural logarithm of the number of distinct subset sums of $1,x,\ldots,x^{n-1}$, and $r$ the largest size of a subset of these positions with all its binary sums distinct.

Use the [multiplicity at the initial prefix](keeping-one-polynomial-in-the-relation-lattices-at-all-later-widths.md#a-constant-factor-for-bounded-multiplicity). That is, on the first $\lceil C_0 r\rceil$ sites take the greatest-rank optimizer of log covolume plus $\ln\sqrt2$ times codimension in the integer relation lattice. The absolute $C_0$ is sufficiently large. Let $m$ be the greatest multiplicity of a nontorsion root of the polynomial gcd of its rows. Take one if the prefix does not fit or there are no such roots.

**Theorem.** Put $L(a)=\ln(2+a)\ln(2+\ln(2+a))$. With an absolute constant,

~~~math
                       \boxed{ S\ll r\,L(m) .}                       \tag{1}
~~~

This replaces the [quadratic dependence on multiplicity](keeping-one-polynomial-in-the-relation-lattices-at-all-later-widths.md#a-constant-factor-for-bounded-multiplicity). In fact we can use $L(k)$, where $k$ counts only distinct record ratios on one backward chain, as defined below. There is no assumption on its length. As before, an estimate for $S/r$ alone does not bound $S/n$ from below by a positive constant.

## A polynomial with no pair of opposite roots

Let $P$ be monic integral with unit constant coefficient and no pair $a,-a$ among its roots. Take $W$ sufficiently large compared with $\deg P$ and $X\ge t_W(P)$, where $t_W$ denotes log Euclidean volume of the fitting coefficient shifts. Mark a nontorsion root $\beta$.

For a sign $\sigma$ put $T(a)=\sigma a^2$. Use the same letter for pushforward. Let $b_a$ be the multiplicity in $P$ and $c=Tb$, so $c_y$ is the sum of multiplicities over $T(a)=y$. Use zero outside the supports. The map is injective on the support of $b$.

If possible, choose a sign for which $c_\beta>0$. Form the backward chain from $\beta$ by taking predecessors in $P$ until none exists. All its members are nontorsion and the chain is finite since a repeated position would give a root of unity. Read

~~~math
                        z_a=\frac{b_a}{b_a+c_a}
~~~

in this backward order. Count the different values strictly between $1/2$ and $1$ which are strictly greater than all preceding values, counting the first if eligible. Write $k$ for this count. If neither sign gives a predecessor, put $k=0$.

**Lemma.** There is a monic integral divisor $A$ of $P$ with

~~~math
              \boxed{\displaystyle
           A(\beta)=0,\qquad A\ \text{has no torsion roots},
                   \qquad t_W(A)\ll X L(k).}                        \tag{2}
~~~

If both signs work, one can choose the smaller record count. When the nontorsion multiplicities are at most $m$, we have $k\le m^2$ by injectivity.

## A matrix for the two lists

We recall the [density construction and pair comparisons (4)–(7)](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#densities-for-all-positions-and-their-squares). Put $d=b+c$. There is a real positive semidefinite matrix $K$ indexed by the support of $d$. Denote its bilinear form by $K(v,w)$ and its quadratic form by $E(v)$. Then

~~~math
 \begin{gathered}
   E(b)+E(c)\ll X,\qquad
          \sum_{a\ne a'}d_a d_{a'} (K_{a,a'})_+\ll X ,
          \\ \sum_{a,a'}b_a b_{a'}
                (K_{T(a),T(a')}-K_{a,a'})_+\ll X .                  \tag{3}
 \end{gathered}
~~~

The second sum runs over the support of $b$ and **includes the diagonal**. For any Galois invariant integer vector $0\le v\le b$, the corresponding monic divisor $P_v$ satisfies

~~~math
                         t_W(P_v)\ll X+E(v).                         \tag{4}
~~~

For clarity, the construction splits the capped optimizer for $P$ into densities of mass one, then at each root averages the original and pushed densities with their multiplicities. The matrix is the Gram matrix for the logarithmic kernel on these densities, averaged over embeddings. The proof of (4) is the [test following (8)](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#stopping-at-the-first-excess) with the selected multiplicities $v$. None of these steps uses the orders of the torsion roots.

For $\sigma=-1$ the circle map adds a half turn after doubling. This translates both pushed densities equally, preserving the pairing and the error bounds. In the last line of (3) the half-turn calculation before the density replacements uses the folded resultant comparison with $a$ and $-a'$. It holds also at $a=a'$ since $a+a'=2a$ is then a nonzero algebraic integer. The sole forbidden case $a=-a'$ never occurs. The very same summed replacement error applies to the diagonal, since its bound already used the full product of the two lists. This proves (3) in the needed form.

Here are two useful consequences. If $v,w$ are supported on this union, both bounded in absolute value by a fixed multiple of $d$ and with $E(v)+E(w)\ll X$, then positive parts, absolute values, maxima and minima of the pair also have energy $O(X)$. Indeed replacing a vector by its absolute value raises energy by at most the total positive off-diagonal error times an absolute constant. Now use $\max(v,w)=(v+w+|v-w|)/2$ and the corresponding minimum formula.

Also, with $z_a=b_a/d_a$,

~~~math
        \sum_{a\ne a'}(-K_{a,a'})_+\,d_a d_{a'}(z_a-z_{a'})^2
                               \ll X .                              \tag{5}
~~~

To see this set $u_a=(b_a,c_a)$ and $v_a=|u_a|$ in Euclidean norm. The quantity $v_a v_{a'}-u_a\cdot u_{a'}$ is at least $\tfrac12 d_a d_{a'}(z_a-z_{a'})^2$, by squaring the two-dimensional determinant and dividing by $v_a v_{a'}+u_a\cdot u_{a'}$. Expand $E(b)+E(c)-E(v)$, use $E(v)\ge0$, and bound the positive off-diagonal error by (3).

## An integral cut on the interval

Given a finite set $\mathcal R\subset(1/2,1)$ of size $k$, we construct a random continuous function $g$ on $[0,1]$, bounded by one in absolute value, with the following properties.

* On each linear piece both the slope and the intercept are integers.
* Its unique zero $\xi$ belongs to $(1/2,1)\setminus\mathcal R$. The sign is negative to the left and positive to the right.
* For all $u,v$ in the interval,

~~~math
                  \mathbb E|g(u)-g(v)|^2
                       \ll L(k)|u-v|^2 .                            \tag{6}
~~~

Begin with $[0/1,1/1]$. Split intervals $[a/q,b/s]$ with $bq-as=1$ at their mediant $(a+b)/(q+s)$. Keep the child containing a uniform point $\theta$ of $[0,1]$, omitting rational points of probability zero. Stop at the first interval with $q+s>M$, where $M=C(k+2)$ for a sufficiently large absolute integer $C$. The two denominators of the final interval are at most $M$.

We condition on an event of probability bounded below. Write $B=C_1\ln(2M)$ with $C_1$ large. Require $\theta\in(2/3,3/4)$ and impose the following three conditions.

1. Throughout the path, the ratio of the larger denominator to the smaller is at most $B$.
2. The number of intervals visited is at most $C_2\ln(2M)\ln(2+B)$.
3. The mediant of the final interval is outside $\mathcal R$.

For the first condition the probability of a violation is $O(\ln(2M)/B)$. Indeed at the first violation, if $q>Bs$, then $Bs<q\le(B+1)s$ because one denominator has just been increased by the other. For each $s$ there are at most $s$ possible integers $q$. The interval is unique for an ordered coprime denominator pair, by $bq-as=1$ and its location in $[0,1]$. It has length $1/(qs)$, so the total for each $s$ is at most $s/(Bs^2)=1/(Bs)$. Sum over $s\le M$ and include the other orientation.

For the second condition the expected number of visited intervals satisfying the ratio condition individually is at most

~~~math
         2\sum_{s\le M}\frac1s
                    \sum_{s\le q\le Bs}\frac1q
                        \ll \ln(2M)\ln(2+B).
~~~

Use Markov's inequality. For the last condition each terminal interval satisfying the first has length at most $4B/M^2$ since $\max(q,s)>M/2$. The terminal intervals have disjoint interiors and distinct mediants, so the excluded probability on these paths is at most $4kB/M^2$. Choose $C_1,C_2$ and then $C$ large enough that the three exclusions together cost less than $1/24$. The conditioning therefore retains probability at least $1/24$.

Give each visited endpoint $a/q$ the value $-1/q$ if it is below $\theta$, and $1/q$ otherwise. Interpolate linearly on all discarded intervals and on the final interval. Adjacent endpoints have determinant one, giving integer slopes and intercepts by solving the two equations. The only change of sign is on the final interval, and the zero there is the mediant. This interval has left endpoint at least $1/2$ since the first split retained the right child.

For a fixed irrational $u$ we bound the expected squared slope at $u$. At a split of $[a/q,b/s]$, if $u$ is in the discarded left child, the slope there is $s$, while the probability of $\theta$ in the right child before conditioning is $1/(s(q+s))$. The contribution is thus at most an absolute constant after conditioning. The other orientation gives slope of absolute value $q$ and the same bound. A contribution is possible only along the path for $u$, up to the length limit in condition 2. If $u$ belongs to the terminal interval for $\theta$, that interval is uniquely determined by $u$. The slope has magnitude $q+s$, so the contribution is $O((q+s)^2/(qs))=O(B)$ or zero. This proves $\mathbb E|g'(u)|^2\ll L(k)$ almost everywhere. Integrating and using Cauchy–Schwarz proves (6).

## Selecting a starting vector and a cap

First suppose $\beta$ has a predecessor for the chosen sign. Take $\mathcal R$ to be the record values in the lemma. For the random function above define

~~~math
   f_+(z)=\min(z,g(z)_+),\qquad
   f_-(z)=\min(z,(-g(z))_+),\qquad
   v_a=d_a f_+(z_a),\qquad h_a=d_a f_-(z_a).
~~~

These are Galois invariant integer vectors since $d_a z_a=b_a$ and each piece has integral slope and intercept. Their supports are disjoint and both are at most $b$. We can choose $g$ such that

~~~math
                        E(v)+E(h)\ll X L(k).                        \tag{7}
~~~

Indeed (6) holds with either $f=f_+,f_-$ in place of $g$ by the elementary Lipschitz bounds for minimum and positive part. For a vector $j_a=d_a f(z_a)$ use also $j'_a=d_a\sqrt{4-f(z_a)^2}$. Then

~~~math
 E(j)+E(j')=4E(d)-\tfrac12\sum_{a,a'}K_{a,a'}d_a d_{a'}
                                      |u_a-u_{a'}|^2,\qquad
           u_a=(f(z_a),\sqrt{4-f(z_a)^2}).
~~~

The second component is Lipschitz in the first on $[0,1]$. Drop $E(j')\ge0$ and use (3), (5) and (6) to obtain the stated estimate in expectation, proving (7).

## Transport through an arbitrary number of squares

Start with $v_0=v$ and iterate on the support of $d$,

~~~math
              v_{j+1}=\min(h,Tv_j),\qquad
              p_j=Tv_j-v_{j+1}.
~~~

Each $v_j$ is supported on the original roots since $h\le b$. All $v_j$ have pairwise disjoint supports. A point reached at two different times would, by injectivity and tracing back the smaller time, give a point of the initial support in the support of $h$. Consequently the $Tv_j$ have pairwise disjoint supports as well. In particular $\sum v_j\le b$ and $\sum p_j\le c$.

We claim uniformly in $l$ that

~~~math
                         E(v_l)\ll XL(k).                           \tag{8}
~~~

The second estimate of (3) gives $\sum_{j<l}(E(Tv_j)-E(v_j))\le O(X)$ by disjointness. Put $p=\sum_{j<l}p_j$. On the support of $p_j$ the next vector $v_{j+1}$ equals $h$. Hence $K(p_j,h-v_{j+1})$ has no diagonal contribution. The first estimate of (3) yields

~~~math
       \sum_{j\lt l}K(p_j,v_{j+1})\ge K(p,h)-O(X),\qquad
                  \sum_{j\lt l} E(p_j)\ge E(p)-O(X) .
~~~

For the second estimate use the pairwise disjoint supports of the $p_j$, so that all cross terms in the expansion of $E(p)$ are off the diagonal. Expanding $E(Tv_j)=E(v_{j+1}+p_j)$ and summing now gives

~~~math
         E(v_l)\le E(v_0)+O(X)-E(p)-2K(p,h)
                    \le E(v_0)+E(h)+O(X).
~~~

This proves (8) with one error term for the entire chain.

Read the backward chain from $\beta$ to the first vertex where $z_a>\xi$. Such a vertex exists because the last one has $z_a=1$. A tie before the first strict crossing would make the **first** such tie a record in $\mathcal R$, which was excluded. Hence $v$ is positive at the crossing and $h$ is positive at every preceding vertex of the backward chain. If the crossing is $l$ steps back, $v_l$ contains $\beta$ with multiplicity at least one.

Every torsion root of $P$ has odd order or twice odd order. An order divisible by four would put both opposite roots in $P$ by conjugacy. Among the two orders $a,2a$ for odd $a$, at most one can occur for the same reason about opposite roots. For a given sign the map $T$ either permutes the primitive roots of a present order, preserving multiplicities, or sends all of them outside the support of $b$. In the first case $c=b$ there, so $z=1/2$ and $v$ is zero. In the second case no image returns to the support. Thus every $v_l$ for $l\ge1$ has only nontorsion roots. For $l=0$ use $\min(v,c)$ instead. This retains $\beta$ by the choice of sign, eliminates all torsion, and has energy $O(XL(k))$ by (3), (7) and the minimum estimate. Equation (4) proves (2).

If neither sign has a predecessor at $\beta$, take $(b-c)_+$ for each sign separately. Each gives a divisor of cost $O(X)$ by (3)–(4), and both retain $\beta$. Their gcd eliminates torsion since each present order is permuted by one sign. Its cost is $O(X)$ by the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations), since the lcm divides $P$ and the nonzero integral resultant has absolute value at least one. This completes the lemma.

## Returning to ordinary sums

As in the [proof using one polynomial](keeping-one-polynomial-in-the-relation-lattices-at-all-later-widths.md#one-polynomial-suffices), assume $n\ge4C_0r$ and take one regular width $w$ in $[\lceil C_0r\rceil,2\lceil C_0r\rceil]$. The other case is immediate. Write $X=B(w)\ll r$ for the minimum there. Use the [prime lift and removal of substitutions](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#preparing-the-polynomial-at-the-prime). The monic integral polynomial $G$ of that optimizer vanishes at a nontorsion unit $\alpha$ reducing to $x$. It has unit constant coefficient, degree $D\le X/\ln\sqrt2$, and $t_w(G)\le X$. We take $C_0$ large enough that $D/w$ is sufficiently small.

Write $G(T)=Q(T^R)$ for $R$ the largest possible power of two, and put $\beta=\alpha^R$. The projection argument in that reference gives $Q(-\beta)\ne0$. Let $Q^-$ be the monic associate of $Q(-T)$ and take

~~~math
           I=\gcd(Q,Q^-),\qquad P=Q/I,\qquad W=\lfloor w/R\rfloor .
~~~

Then $P(\beta)=0$, it has no opposite pair and its nontorsion multiplicities are at most $m$ by the prefix divisibility and the substitution. Splitting the shifts by residues gives $t_W(Q)\le X/R$. Since reflection preserves volume, the gcd and lcm inequality gives $t_W(I)\le2X/R$. The [quotient estimate at half the width](removing-roots-of-unity-by-following-the-multiplicities-under-squaring.md#preparing-the-polynomial-at-the-prime) gives $t_W(P)\ll X/R$. Indeed in that calculation take $Q,I$ as the two polynomials. Both degrees are at most $D/R\ll X/R$ and small compared with $W$.

By (2) the polynomial $F(T)=A(T^R)$ has no torsion root, is monic integral with unit constant coefficient, vanishes at $\alpha$ and hence at $x$ upon reduction, and satisfies

~~~math
       \deg F\le D\le w/2,\qquad
          t_w(F)\le R\, t_{W+1}(A)\ll X L(k).
~~~

One extra shift at most doubles the volume in logarithms by subadditivity. Applying [the single-polynomial theorem (2)](keeping-one-polynomial-in-the-relation-lattices-at-all-later-widths.md#one-polynomial-suffices) gives $S\ll r L(k)$, proving (1) since $L(m^2)\ll L(m)$.

In particular if $S/r$ tends to infinity, at least one sign must have a predecessor and every sign with a predecessor must have at least $\exp(c(S/r)/\ln(2+S/r))$ distinct records for an absolute $c>0$. This follows by inverting the bound on $S/r$. We have no uniform bound on the record count.
