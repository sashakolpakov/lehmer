# One real recurrence at energy inverse to the binary growth rate

## The bound at the original width

Let $p$ be an $n$-bit prime, let $x$ have order at least $n$ modulo $p$, and put

~~~math
     S=\ln\left|\left\{\sum_{i\in I}x^i:I\subseteq[0,n)\right\}\right|,
     \qquad t_i(a)=[a x^i]_p/p,\qquad E(a)=\sum_{i\lt n}t_i(a)^2 ,
~~~

with centered representatives. Write $L$ for the forward shift. There are absolute positive constants $c_0,c,C$ with the following property. If $S\le c_0 n$, there is one monic integer polynomial $G$ with $|G(0)|=1$ such that

~~~math
      \boxed{\displaystyle
          \deg G\le CS,\qquad \ln M(G)\le CS/n,\qquad
          E(a)\le c\,n/S\quad\Longrightarrow\quad G(L)t(a)=0 .}        \tag{1}
~~~

The equation holds **over the reals on every fitting window**, including both ends. We allow $G=1$ when the family contains only the zero word. Otherwise $G(x)=0\bmod p$. This applies to the whole family at once, with a growing energy budget as $S/n\to0$.

For a cutoff $0\le B\le c n/S$, the least common monic annihilator over the rationals for $E(a)\le B$ has degree

~~~math
          \boxed{\displaystyle
             d_B\ll \frac{S}{1+\ln(n/(S(1+B)))}.}                     \tag{2}
~~~

Here and below take $c+c_0<1$. In particular, the real rank of **all** centered frequency rows at bounded energy is $O(S/\ln(n/S))$ as $S/n\to0$. This also bounds the rank of their stacked matrices of consecutive windows, irrespective of the number of rows.

The proof works as well for powers of an algebraic unit $\alpha$ in $\mathbb Z[\alpha]$ with $S$ computed in that ring. In this version take all centered readings of additive characters on the powers, in turns. A consequence for a nonconstant periodic character of prime period $q$ and energy $E$ in one period is

~~~math
       \boxed{\displaystyle
       -\ln\max_y\Pr\left(\sum_{i\lt n}\epsilon_i\alpha^i=y\right)
                            \gg \frac{\min(n,q)}{1+E}}                \tag{3}
~~~

for independent fair bits. This removes a power of $1+E$ in the earlier [periodic estimate (1)](../2026-12-19/a-periodic-orbit-bound-at-the-actual-binary-width.md) when $q=n$. At $q\ge n$ no bound on the concentration of energy on short arcs is needed.

## Entropy of a real solution on an interval

We first give the estimate that lets us extend a recurrence. Use either the finite or algebraic setting. On an interval of $w$ consecutive sites suppose we have centered character rows which agree there with real bi-infinite sequences satisfying a common monic integer recurrence with unit constant term. Let $Q$ be their least common monic annihilator over the rationals, $d=\deg Q>0$, and $H_Q=\ln M(Q)$. It divides every common polynomial over the rationals and is integral with unit endpoints by Gauss's lemma. Assume $w\ge16d$, $H_Q\le u=\ln\sqrt2$ and the squared norm of each row on the interval is at most $B$. Then

~~~math
   \boxed{\displaystyle
    \frac{w H_Q}{240}+\frac d2\ln\frac{w}{C_1d(1+B)}
                              \le S}                                  \tag{4}
~~~

for an absolute $C_1\ge1$. For a family of sequences on different intervals of length $w$ each interval is reindexed to start at zero. A shift of a character row is again a character row, and the annihilator is invariant under shifting the extension.

**Upper bound.** Put $v=\lfloor w/2\rfloor$. Use as rows the length-$`v`$ segments at offsets $0,\ldots,d-1$ of each sequence. A rational polynomial $R$ of degree below $v$ is in the kernel precisely when $Q\mid R$. Indeed $R(L)$ applied to each extended sequence gives a solution to the recurrence $Q$ with $d$ consecutive zeros, hence zero everywhere. This proves the claim by minimality. The rank of the map on rational inputs is therefore $d$.

Select at most $d$ of the rows with the same rational kernel, successively adding a row whenever it strictly decreases the dimension of that kernel. This also works with irrational entries. For fair independent bits let $Y$ consist of their real sums against these selected rows, and let $Z$ be the ordinary group sum on the first $v$ powers. By the kernel identity, $Y$ has the same entropy $h_v$ as the binary polynomial modulo $Q$ in $\mathbb Z[T]/(Q)$. Given $Z$, each coordinate of $Y$ is known modulo one. As in the [entropy argument on translates](ordinary-binary-sums-from-two-nonsingular-blocks-of-centered-residues.md#entropy-on-translates-of-the-integer-lattice), comparison with a Gaussian at the unconditional mean gives

~~~math
          h_v\le S+d\ln\Theta(z)+zd B/4
                   \le S+\frac d2\ln(C_2(1+B)) .                     \tag{5}
~~~

Here $z=1/(1+B)$, $\Theta(z)=\sum_{j\in\mathbb Z}e^{-zj^2}\le1+\sqrt{\pi/z}$, and $C_2$ is absolute.

**Lower bound.** Let $h_j$ be the same entropy modulo $Q$ at any length $j$. Every increment $h_{j+1}-h_j$ is at least $H_Q/48$. First these increments decrease weakly. Since $T$ acts invertibly, the increment is the mutual information of the first bit and the length-$`(j+1)`$ sum. Adding a further independent term cannot increase that information. Second, the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $h_j\ge jH_Q/48$. In fact every rank-$`r`$ lattice of relations consists of multiples of $Q$ and has covolume at least $M(Q)^r$. Choose an integral basis in increasing order of distinct last occupied positions, by integer elimination. On orthogonalizing, each residual is a real multiple of $Q$ with leading coefficient a nonzero integer. Its coefficient norm is at least $M(Q)$ by Jensen and Parseval. Thus the minimum of $(j-r)u+\ln\det$ is at least $jH_Q$. The bound at arbitrarily large $j$ proves the bound on every increment.

On the first $\lfloor v/2\rfloor$ positions take $b=\lfloor v/(2d)\rfloor$ consecutive blocks of length $d$. Each is a basis over the rationals, because $T$ acts invertibly. The [collision calculation by Hölder](ordinary-binary-sums-from-two-nonsingular-blocks-of-centered-residues.md#entropy-on-translates-of-the-integer-lattice) gives

~~~math
       h_{\lfloor v/2\rfloor}\ge d\ln\frac{4^b}{\binom{2b}{b}}
                       \ge \frac d2\ln(b+1)
                       \ge \frac d2\ln\frac{w}{8d}.
~~~

The middle bound follows by multiplying $1-1/(2j)$ for $1\le j\le b$ and using $\sum_{j=1}^b1/j\ge\ln(b+1)$. The remaining at least $w/5$ sites contribute at least $w H_Q/240$ by the increment bound. Comparison with (5) proves (4). The use of **both** terms is important. The logarithmic term absorbs the cost of recording the integer parts even when $B$ grows in proportion to $w/S$.

## Finding a recurrence on a short interval

Write $\Lambda_j$ for the lattice of integer relations on the first $j$ powers in the given group. Set $b_0=\lceil 10^5 S\rceil$, taking $c_0$ sufficiently small that $64 b_0\le n$. At each width $j\in[b_0,2b_0]$ take the greatest-rank minimizer $M_j$ of

~~~math
                (j-\mathop{\mathrm{rank}}M)u+\ln\det M,\qquad
                   M\subseteq\Lambda_j .
~~~

Its cost is at most $48S$ by the binary comparison above, since the shorter support is contained in the full one. Each minimizer is saturated in $\mathbb Z^j$. This is immediate for the kernel at an algebraic unit by taking the saturation. In the prime cycle the index in the saturation divides $p$ by primitivity in $\Lambda_j$, and is at most $e^{48S}<p$ for small $c_0$.

As in the [shorter relation lattice argument](../2026-12-19/a-periodic-orbit-bound-at-the-actual-binary-width.md#a-relation-lattice-at-a-shorter-width), the two zero paddings carry $M_j$ into $M_{j+1}$. This follows by comparing the intersection and sum with the original lattices and using maximality of rank. The codimensions are therefore nonincreasing, since a nonzero subspace together with its shift gains at least one dimension. They are at most $48S/u$, so there is a tie at $m,m+1$ in this interval. At the tie $M_m$ has as a basis all fitting shifts of a primitive polynomial $F$ of degree $D$ equal to the codimension.

For clarity, if $V$ is the rational span at the tie and has dimension $r$, then $\dim(V+TV)=r+1$. For $r>1$, the subspace of $f\in V$ with $Tf\in V$ has dimension $r-1$ and together with its shift spans $V$. Induction from a line gives consecutive shifts of a single primitive polynomial. Both end sites occur in $V$, because a missing end would let us translate $M_m$ by one position inside the same width, giving another minimizer that must lie in $M_m$ by the same sum and intersection argument. Thus the polynomial has nonzero endpoints and degree $D$. Saturation and Gauss's lemma give the lattice basis.

For any polynomial $P$ let $T_P(j)$ be the volume of its first $j$ coefficient shifts, with $T_P(0)=1$. At the tie,

~~~math
       1\le D\le48S/u,\qquad
       (m-D)\ln M(F)\le\ln T_F(m-D)\le48S .                            \tag{6}
~~~

Here $D=0$ would imply a relation with a single coefficient one. The first inequality involving the volume follows as in the proof of (4). Since $\ln M(F)<u$, both end coefficients have modulus one. Take $F$ monic.

Every centered character segment $z$ of length $m$ and squared norm below $1/2$ annihilates $M_m$ over the reals. Indeed the pairing is integral, and if nonzero its kernel in $M_m$ has rank one less. By optimality the length of the rank-one quotient perpendicular to the kernel is at most $e^u=\sqrt2$. Its generator would have pairing a nonzero integer with $z$, contradicting Cauchy–Schwarz.

## Extending from one interval to both ends

Take a nonzero character row $t$ of total squared norm $E\le c n/S$. Some position belongs only to intervals $J$ satisfying

~~~math
                  \sum_{i\in J}t_i^2\le 4E|J|/n .                     \tag{7}
~~~

In fact greedily take disjoint violating intervals in nonincreasing order of length. Their total length is below $n/4$, and their triple enlargements cover all violating intervals.

Start with any interval of length $32m$ containing this position. Its squared norm is at most $128cm/S<1/2$ for small enough absolute $c$ by the choice of $m$. Every length-$`m`$ window there annihilates $M_m$, so all fitting shifts of $F$ annihilate the segment. Each shift fitting in the segment occurs in some such window. The segment therefore has a unique bi-infinite real extension solving the recurrence $F$. Write $Q$ for the monic generator of the ideal of rational polynomials annihilating this extension. If the extension is zero, use $Q=1$.

Suppose the actual readings agree with this extension on an interval of length $w\ge32m$ containing the starting segment. We claim that

~~~math
                       H_Q\ll S/w.                                    \tag{8}
~~~

This is immediate for $Q=1$. Otherwise use (4) with $d\le D$, $H_Q\le\ln M(F)<u$, $B=4Ew/n\le4cw/S$. Since $d\le48S/u$, $w\ge S$ and $c\le1$, the logarithm in (4) is bounded below by an absolute negative constant. This proves (8) independently of the final choice of $c$.

Put $k=m-D$ and $j=w+1-d$. The [Gram increment estimate for factors (1)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md) applies to $Q\mid F$ since $k\ge4D$ and $j\ge4k$. By (6) and (8),

~~~math
     R=\ln\frac{T_Q(j)}{T_Q(j-1)}
          \le H_Q+C_3\frac{\ln T_F(k)-k\ln M(F)+D}{j}
          \le C_4 S/w .                                               \tag{9}
~~~

For a solution of $Q$ on $w+1$ sites, the square of either endpoint is at most $1-e^{-2R}$ times its total squared norm. Indeed the first or last coordinate projects onto the span of the $j$ shifts of $Q$ with squared norm $T_Q(j-1)^2/T_Q(j)^2$, by the diagonal cofactor of the row Gram matrix and the unit endpoint coefficient. Consequently the predicted value $a$ on either adjacent site satisfies

~~~math
              |a|^2\le (e^{2R}-1)\,4Ew/n\le C_5 c<1/4 .              \tag{10}
~~~

The prediction is zero if $Q=1$. The actual next value is congruent to $a$ modulo one, since the actual sequence satisfies $F$ modulo one, the extension satisfies $F$ exactly and the two endpoint coefficients are units. Thus centering forces agreement. Repetition gives agreement on the entire word. There is no need to budget an error separately for every enlargement of the interval.

## All the rows together

Every extension just obtained is annihilated by the same $F$. For all rows of energy at most $B\le c n/S$, let $G_B$ be their least common monic annihilator over the rationals. This is well defined even for infinitely many readings, since the ideal contains $F$. Write $d_B=\deg G_B\le D$. Conversely any polynomial of degree at most $D$ annihilating every finite row also annihilates the extensions, as its values on each extension satisfy $F$ and have at least $n-D\ge D$ consecutive zeros. In particular $G_B$ is minimal for the finite rows. At a prime the first recurrence equation of any nonzero row gives $G_B(x)=0\bmod p$.

Apply (4) at $w=n$ simultaneously to this family when $d_B>0$. It gives

~~~math
          \frac{n\ln M(G_B)}{240}
              +\frac{d_B}2\ln\frac{n}{C_1 d_B(1+B)}\le S.             \tag{11}
~~~

Since $d_B=O(S)$ and $S(1+B)/n\le c_0+c$, we obtain (1) and (2). Every segment of length at least $d_B$ solves the same recurrence, so the real dimension of their span at any common length is at most $d_B$.

## Periodic characters

Let $P$ be the minimal polynomial of an algebraic unit $\alpha$ and $t$ a centered real word on a cycle of length $q$ with $P(L)t$ integral. Every arc of this word is an additive character reading on powers of $\alpha$, because the integral relations are multiples of $P$. Put

~~~math
        E_W=\max_{|J|=W}\sum_{i\in J} t_i^2,\quad
        r=\#\{k\bmod q:\widehat t(k)\ne0\},\qquad
        A_n=-\ln\max_y\Pr\left(\sum_{i\lt n}\epsilon_i\alpha^i=y\right),
~~~

where $J$ ranges over cyclic arcs. For **every** $1\le W\le\min(n,q)$,

~~~math
                 A_n\gg\min\{r,W/(1+E_W)\}.                            \tag{12}
~~~

Indeed $S_W\le96 A_W\le96 A_n$ by the binary comparison and monotonicity of peak cost. If $S_W$ is below a sufficiently small absolute multiple of $W/(1+E_W)$, then (1) applies simultaneously to all $W$-arcs. Thus $G$ annihilates the real word around the whole cycle. Fourier transformation gives $r\le\deg G\ll S_W$. At prime $q$ a nonconstant word forces a primitive $q$-th root to be a zero of $G$, giving $\deg G\ge q-1$. This is impossible for the same sufficiently small multiple. Use $W=\min(n,q)$ to prove (3).

In fact whenever a Fourier coefficient at an index coprime to $q$ is nonzero, the term $r$ can be omitted in (12) even for composite $q$. The initial polynomial $F$ at width $m\le W$ is divisible by $G$, so every row of $M_m$ vanishes at a primitive $q$-th root. The [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) gives $\ln T_F(m-D)>(m-D)(\ln2)/3$, contradicting (6).

For a prime-cycle multiplier as in (1), use the unit $\alpha$ from the [transfer to the original finite reading](../2026-12-19/a-periodic-orbit-bound-at-the-actual-binary-width.md#the-original-finite-reading-and-its-periodic-tests) whenever the original peak cost $A_n(x)$ is below a sufficiently small multiple of $n$. Its peak cost is at most $96 A_n(x)$. Thus for every prime $q$, with $\tau_q(P)$ the least energy of a nonconstant periodic reading of that unit and infinity for an empty collection,

~~~math
              A_n(x)\gg\frac{\min(n,q)}{1+\tau_q(P)} .
~~~

In particular if $A_n(x)/n\to0$, **every** prime period $q\ge n$ must have $1+\tau_q(P)\gg n/A_n(x)$. Finding even one such period of bounded energy for each selected unit would suffice for uniform exponential growth. The estimate supplies a necessary condition for slow growth and leaves that existence question open.
