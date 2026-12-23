# A uniform neutral gain on two adjacent binary rows

The [neutral boundary estimate](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md) has a finite-width version. It allows the degree, prime and stride to vary together. Its error depends on the number of conjugates off the unit circle and the available log width. The proof charges close ratios of conjugates to a sum of discriminants, with the multiplicities included. It separates the surviving ratios into several lists and attains every residue of the order using a short part of the second row.

## A finite inequality

Let $Q\ge2$, let $p$ be a $2Qm$-bit prime, and let $x$ have order greater than $\sqrt p$. Write

~~~math
 B=\sum_{i=0}^{m-1}\{0,x^{Qi}\},\quad S=\ln |B|,\quad
       T=\ln\frac{|B+xB|}{|B|},\qquad s=S/m.
~~~

Assume $m$ sufficiently large and

~~~math
             1/200\le s\le 1/100,\qquad
       T\le10^{-7}\left(\frac{\ln m}{\ln\ln m}\right)^2.
~~~

The [one-collision theorem (4)](two-adjacent-binary-rows-at-arbitrary-stride.md#when-a-collision-forces-a-common-number-field) then gives a nontorsion unit $\alpha$ reducing to $x$, with $\theta=\alpha^Q$ of the same degree $d\le10T$. Put

~~~math
 \begin{gathered}
  L=\mathbb Z[\theta],\qquad M=[L+\alpha L:L],\qquad H=\ln M(\theta),
    \qquad r=\#\{\tau:|\tau\theta|\ne1\},
  \\ X=\frac{d\ln(2d)+d^2 H}{\ln m},\qquad
  a=\min\left(d,r+\frac{d\ln(2d)}{\ln m}+\sqrt{rX}\right).
 \end{gathered}
~~~

The $M$ without an argument is an additive index. All embeddings count, including both members of conjugate pairs. With an **absolute** constant $C$,

~~~math
 \boxed{\displaystyle
        T\ \ge\ \ln M+d\ln2+\frac{3}{2\pi}d s^2
                             -C a\ln(ed/a).}                         \tag{1}
~~~

In particular when $r=o(d)$ and $rH=o(\ln m)$,

~~~math
     \ln\frac{|B+xB|}{M\,2^d |B|}
           \ \ge\ \left(\frac{3}{80000\pi}-o(1)\right)d.             \tag{2}
~~~

For $T=O(\ln m)$ the condition $r=o(d)$ alone suffices. For any sequence of Salem lifts with $Q\to\infty$, (2) holds throughout the displayed range of $T$. Indeed $Q\ln M(\alpha)=H\le s$ as checked below, so $d\to\infty$ by finiteness in bounded degree. The main term in (2) is a gain beyond both the index and the dimension. The estimate still allows bounded $T$ for a fixed lift. It does not establish [divergence at one fixed stride](counting-zeros-of-a-polynomial-of-two-row-ratios.md#what-happens-at-an-individual-stride).

## Consequences of the lift

We have $`T<S`$, and the log doubling of the row is at most $2T=o(m/\ln(2m))$ by the triangle inequality. Thus the one-collision theorem applies, preserving the entire binary partition up to length $2Qm$. Write $`A=\sum_{i<m}\{0,\theta^i\}`$ with indices starting at zero. Then $`|A|=|B|`$ and $`|A+\alpha A|=|B+xB|`$. Moreover $`H\le(S+106T)/m<1/50`$, so $H\le s$ by the [binary volume estimate (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain).

Conversely $S\le mH+d\ln(8m)$ by norm packing. Indeed at each embedding the radius of the enclosing box is $`m\max(1,|\tau\theta|)^m`$. After dividing each coordinate by its radius, two distinct readings have separation at least $\exp(-mH/d)/m$ in the maximum of the real and complex moduli, since their difference has nonzero integral norm. Pack disjoint balls of half that radius. Thus $H\ge1/300$ for all sufficiently large $m$.

Since $L+\alpha L\subseteq\mathbb Z[\alpha]$, the index $M$ is at most $[\mathbb Z[\alpha]:L]$. The square of this last index is the ratio of the absolute discriminants of the two orders. Hadamard on the Vandermonde matrix bounds the numerator by $d^d e^{2(d-1)H}$, and the denominator is a positive integer. We conclude that

~~~math
       d\le 10^{-6}\left(\frac{\ln m}{\ln\ln m}\right)^2,
          \qquad 1/300\le H\le s,\qquad \ln M\le m^{1/4}.            \tag{3}
~~~

## Uniform coverage of additive quotients

Fix $`c_0>0`$. Let $\theta$ be any algebraic unit of degree $d$ satisfying the degree bound in (3) with $`c_0/d\le H\le1`$. Let $J$ be any finite-index additive subgroup of $L=\mathbb Z[\theta]$ of index $N$ with $\ln N\le m^{1/4}$. Then independent fair bits on the first $l=\lfloor m^{3/4}\rfloor$ powers have probability

~~~math
       \frac1N\big(1+O(N e^{-m^{1/3}})\big)
~~~

in **every** coset modulo $J$, uniformly for all sufficiently large $m$ depending only on $`c_0`$. In particular every residue occurs. This concerns fair words and only requires the stated numerical bounds.

### The coefficient bound

Let $P$ be the monic minimal polynomial of $\theta$, with roots $`z_i`$. Set $`R_i=\max(1,|z_i|)`$, $`w_i=z_i/R_i^2`$ and $\rho=1-1/d$. For any indices $i\ne j$,

~~~math
    \ln\frac{|z_i-z_j|}{R_i R_j}
     \le \ln|1-\rho w_i\overline{w_j}|-\tfrac12\ln\rho.
~~~

Indeed folding the roots into the disk gives $`|z_i-z_j|/(R_iR_j)\le|1-w_i\overline{w_j}|`$ by squaring, and $`|1-\rho u|\ge\sqrt\rho\,|1-u|`$ on the disk. Sum the log inequality over ordered distinct pairs. The discriminant has absolute value at least one, $-\tfrac12\ln\rho\le1/d$, and inserting the diagonal on the right costs at most $d\ln d$. Expanding the logarithm over all pairs gives

~~~math
    \sum_{k\ge1}\frac{\rho^k}{k}\left|\sum_i w_i^k\right|^2
                  \le 2(d-1)H+d+d\ln d\le3d\ln(2d).
~~~

For $`|z|=1`$ the same folding inequality applied to $z$ and each $`z_i`$ gives

~~~math
  \ln|P(z)|\le H+1+
      \left|\sum_{k\ge1}\frac{\rho^k\bar z^k}{k}\sum_i w_i^k\right|
            \le 2+\sqrt{3d\ln(2d)\ln d}
~~~

by Cauchy–Schwarz. Bounding each coefficient by the maximum on the circle yields

~~~math
        \ln\|P\|_1\le 6\sqrt d\ln(2d),\qquad
                    \|P\|_1^2\le m^{1/16}
~~~

for the sum of absolute coefficients, since $\ln(2d)\le3\ln\ln m$ for large $m$.

### A nontrivial phase in every block

Let $\chi$ be a nontrivial additive character of $L/J$ of order $q\le N$. In any block of

~~~math
       R=d+1+\left\lfloor\frac{d(\ln q+d+1)}{H}\right\rfloor
~~~

consecutive powers beginning at $\theta^j$, write $`\chi(\theta^{j+i})=e^{2\pi\mathrm i y_i}`$ with $`y_i\in[-1/2,1/2]\cap q^{-1}\mathbb Z`$. At least one $`|y_i|`$ is at least $`1/(2\|P\|_1)`$. Otherwise, with $`P(T)=\sum_{t=0}^d p_t T^t`$, every sum $`\sum_{t=0}^d p_t y_{i+t}`$ fitting inside the block is an integer of absolute value less than $1/2$. Hence the $`y_i`$ satisfy the recurrence of $P$ exactly.

By nondegeneracy of the trace pairing there is $c\in\mathbb Q(\theta)$ with $`y_i=\mathop{\mathrm{Tr}}(c\theta^i)`$ on the first $d$ entries and therefore on the entire block. It is nonzero, since the first $d$ powers in the block form a basis of $L$ as $\theta$ is a unit. For each embedding $\tau$ write

~~~math
                \frac{P(T)}{T-\tau\theta}=\sum_{t\lt d} b_{\tau,t}T^t.
~~~

Evaluation at the conjugates gives
$`\tau(cP'(\theta))=\sum_{t<d}b_{\tau,t}y_t`$.
The coefficients are integral over $\mathbb Z$, so $q cP'(\theta)$ is a nonzero algebraic integer. Using the last $d$ entries gives the same identity for $c\theta^{R-d}$ with $`y_t`$ replaced by $`y_{R-d+t}`$. Both right sides are bounded by $`\prod_{\sigma\ne\tau}(1+|\sigma\theta|)\le 2^d e^H`$. Taking the smaller bound for $`|\tau(cP'(\theta))|`$ at each embedding shows that

~~~math
    0\le\ln|N_{\mathbb Q(\theta)/\mathbb Q}(q cP'(\theta))|
              \le d(\ln q+d\ln2+H)-(R-d)H<0,
~~~

a contradiction. This proves the phase assertion.

We have $R\le m^{1/3}$ for all sufficiently large $m$, by the bounds on $d,H$ and $\ln N$. Each full block therefore gives a factor at most $`\exp(-1/(2\|P\|_1^2))`$ in the absolute character average of the fair sum, by $`|\cos(\pi y)|\le e^{-2y^2}`$ on $[-1/2,1/2]$. The full average is at most

~~~math
       \exp\left(-\frac{\lfloor l/R\rfloor}{2\|P\|_1^2}\right)
                  \le \exp(-m^{1/3}),
~~~

since $3/4-1/3-1/16=17/48>1/3$. Fourier inversion proves the claim.

### Applying coverage to two rows

For $J=L\cap\alpha^{-1}L$ the index is $M$, by multiplication by $\alpha$ modulo $L$. By (3) the result applies with $`c_0=1/300`$, so the first $l$ positions attain every residue. Each gives a separate translate of $A$ modulo $L$ on adding the second row, so $T\ge\ln M$. Thus (1) is immediate on increasing $C$ if $a/d$ is above any fixed positive threshold. We may take $a/d$ sufficiently small below.

## How many ratios need to be removed

For a Galois-invariant set of $D$ distinct algebraic units, write $h$ for the sum of their positive log moduli. If $2\le D\le d^2$, the number of ordered pairs of different members at distance at most $m^{-1/2}$ is

~~~math
                   \ll \frac{D\ln(2D)+D h}{\ln m}.                   \tag{4}
~~~

Apply the folding argument above with $D$ in place of $d$. At each close pair its left side is at most $-\tfrac12\ln m$ and its right side is at least $-\ln D$. Thus the slack is at least $\tfrac14\ln m$ by (3). The discriminant of the polynomial with the given roots is a nonzero integer by Galois invariance and integrality. The sum of the logarithms of the folded factors over all ordered pairs is nonpositive by the series expansion. As in the coefficient bound, the total slack is therefore at most $2(D-1)h+D+D\ln D$. This proves (4).

Apply (4) first to the conjugates of $\theta$. Delete every neutral conjugate in a close pair, also deleting partners under complex conjugation. We retain $b$ neutral conjugates $`z_1,\ldots,z_b`$ with $d-b\ll r+d\ln(2d)/\ln m\le a$ when $`a<d`$, hence $b\ge d/2$ and $b\ge4$ in the case under consideration.

Next take **all** ordered ratios of distinct conjugates of $\theta$ before deletion. For a value $t$ let $`n_t`$ be its multiplicity on that list. Keep for now just values $t$ of infinite order. For $l\ge1$ consider the Galois-invariant set of values with $`n_t\ge l`$, of size $`D_l`$ and total positive log modulus $`h_l`$. We have

~~~math
       \sum_l D_l\le d^2,\qquad
       h_l\le 2dH/l,\qquad D_l\le d^2/l .
~~~

For the height estimate sum the positive parts of all differences of log radii, bounded in total by $2dH$ since the positive and negative log radii each have absolute sum $H$.

Use $g=\lceil\sqrt{X/r}\rceil$ colors. Order the ratio values by decreasing multiplicity. Give each value any color in which its distance from all earlier values exceeds $m^{-1/2}$, rejecting the value only when all colors are blocked. Every rejected $t$ then has $g$ distinct earlier neighbors within distance $m^{-1/2}$, each of multiplicity at least $`n_t`$. At **each level** $`l\le n_t`$ this accounts for $g$ ordered close pairs starting at $t$. Therefore by (4), counting an empty or singleton level at zero cost,

~~~math
     g\sum_{\rm rejected} n_t
        \ll \frac{\sum_l (D_l\ln(2d)+D_l h_l)}{\ln m}
        \ll \frac{d^2\ln(2d)+d^3H}{\ln m}=dX.                       \tag{5}
~~~

Here $`\sum_l D_l h_l\le 2d^3H\sum_{l\ge1}l^{-2}`$. The choice of $g$ gives $X/g\le\sqrt{rX}$ and $rg\le r+\sqrt{rX}$.

A class of conjugates modulo roots of unity has at most $r$ members, by sending one of them off the circle. Hence the total count of ordered torsion ratios is at most $dr$. In the retained $b$ coordinates mark the ordered pairs $i\ne j$ whose ratio is torsion or rejected. There are $O(da)$ marked pairs. Every unmarked ratio has at most $2r$ representations since a single Galois automorphism sends that ratio off the circle and then each representation must use at least one of the $r$ off-circle images. This uses Kronecker's theorem for the unit ratio.

## The volume of the finite projection

Use the real coordinates of the [neutral projection](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#an-upper-bound-on-the-region-containing-almost-all-readings) on the $b$ retained conjugates. Thus the columns $`u_j`$ have length $\sqrt b$ and become $`(z_i^j)_{i=1}^b`$ under a unitary change of basis. Let $U$ be a uniformly sampled column, $`0\le j<m`$. Put

~~~math
        Z_m=\frac1m\sum_{j\lt m}[-1/2,1/2]u_j,\qquad
                 V=\mathbb E UU^*,\qquad W=V^{-1/2}U .
~~~

The diagonal entries of $V$ in the complex basis are one. Every other entry is at most $2/\sqrt m$ in modulus by separation and geometric summation. Thus $`\|V-I\|\le 2b/\sqrt m`$ and $W$ is isotropic with $`\|W-U\|\ll b^{3/2}/\sqrt m`$ pointwise.

Use the [squared determinant weighting (5)–(8)](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#a-lower-bound-for-the-full-projected-volume) for $b$ independent copies of $W$. For the rank $k$ projection $P$ after the first $b-k$ columns, we claim that the expected variance tested on an independent copy satisfies

~~~math
                       \mathbb E_*\mathop{\mathrm{Var}}_W\|PW\|^2
                                      \ll k a .                       \tag{6}
~~~

Indeed replacing the squared length by $`\|PU\|^2`$ changes it by $O(b^2/\sqrt m)=o(1)$. For the latter subtract $k$ and split $`UU^*-I`$ into the matrices on the marked and unmarked pairs. At each fixed $U$ the marked matrix $A'$ has trace zero and squared Frobenius norm $O(da)$. Hence the expected square of $`\mathop{\mathrm{tr}}(PA')`$ is $O(k a)$ by [the projection identity (8)](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#the-two-moments-of-the-projection).

For the unmarked part, at fixed $P$ the trace on column $j$ is a sum of the form $`\sum_t c_t t^j`$. The distinct $t$ are on the unit circle and separated by more than $m^{-1/2}$ within each color. By the multiplicity estimate,

~~~math
                      \sum_t |c_t|^2\le 2r\|P\|_{\rm F}^2=2rk .
~~~

Within each color the matrix of the averages of $(t\bar t')^j$ is within $2d^2/\sqrt m=o(1)$ of the identity in operator norm. Cauchy–Schwarz over the $g$ colors therefore bounds the mean squared trace by $O(grk)=O(ak)$. This proves (6) by the squared triangle inequality. There is no requirement that marking be symmetric in the two indices.

Now the expected log density in the squared determinant weighting is at most $`\sum_{k=1}^b\ln(1+C a/k)\ll a\ln(ed/a)`$ by (6). Undoing the coordinate change costs a volume factor $(\det V)^{1/2}=\exp(O(b^2/\sqrt m))$. The same determinant and Stirling calculation as for the limiting body gives

~~~math
          \mathop{\mathrm{vrad}}(Z_m)\ge
             \frac1{\sqrt{2\pi}}\exp(-O((a/b)\ln(ed/a))).            \tag{7}
~~~

## A finite net and the entropy bound

Set $`\lambda=\pi^2 a_b/(3s)`$ with $`a_b`$ the spherical density at zero in the [calculation of (3)](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#an-upper-bound-on-the-region-containing-almost-all-readings). Both $\lambda$ and its reciprocal are bounded absolutely in our range. Use the body

~~~math
 K=\bigcap_{\|v\|=1}
 \left\{x:\langle v,x\rangle\le
      \frac{\mathbb E\ln(2\cosh(\lambda\langle v,U\rangle/2))-s}
                    {\lambda} + m^{-1/4}\right\}.
~~~

It contains a Euclidean ball of absolute positive radius. For the centered normalized projection of $A$, the proportion outside $K$ is at most $\exp(-c m^{3/4})$. Indeed use a net of mesh $m^{-1/4}/(4\sqrt b)$ and half the displayed margin. The projection norms and the Lipschitz constants of the first term of the threshold are at most $\sqrt b/2$. The exponential moment bound on each net direction costs at most $\exp(-\lambda m^{3/4}/2)$ after division by $e^{ms}$, and the net has log size $O(b\ln m)=o(m^{3/4})$. The spherical calculation uses only $`\|U\|=\sqrt b`$. Consequently

~~~math
             \mathop{\mathrm{vrad}}(K)\le
                 \frac{1-3s^2/\pi+O(1/b)}{\sqrt{2\pi}}+m^{-1/4}.      \tag{8}
~~~

For the other row reserve its first $l=\lfloor m^{3/4}\rfloor$ positions. They attain every residue by [uniform coverage](#uniform-coverage-of-additive-quotients). In each residue the centered projection of the second row therefore forms a net in the rotated $`Z_m`$ with Euclidean mesh $`O(\sqrt b\,m^{-1/4})`$. Indeed, starting with real coefficients in $[0,1]$, round independently on the remaining positions with the prescribed means. This costs at most $\sqrt{b/(4m)}$ for some choice of bits. Use the reserved positions to correct the residue at cost at most $l\sqrt b/m$. Multiplication by $\alpha$ preserves all the neutral moduli since $\alpha^Q=\theta$.

The [projected net inequality](../2026-12-21/the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#growth-from-a-projected-net) now applies separately to the $M$ disjoint output cosets. The mesh in units of $K$ is $`O(\sqrt b\,m^{-1/4})`$, so smoothing at its square root costs $O(b^{5/4}m^{-1/8})=o(1)$ in the logarithm. Discarding the exceptional first inputs costs $o(1)$ as well. This gives

~~~math
          T\ge\ln M+
                   b\ln\left(1+\frac{\mathop{\mathrm{vrad}}(Z_m)}
                                        {\mathop{\mathrm{vrad}}(K)}\right)-o(1).
~~~

Substitute (7) and (8). As in the fixed-field proof, the log loss from (7) is at most $O(a\ln(ed/a))$, and $\ln(1+1/(1-t))\ge\ln2+t/2$ at $t=3s^2/\pi$. Replacing $b$ by $d$ in the two leading terms costs $O(a)$. This proves (1). Finally

~~~math
    \frac{\sqrt{rX}}d
        =\left(\frac rd\frac{\ln(2d)}{\ln m}
                         +\frac{rH}{\ln m}\right)^{1/2}.
~~~

Thus $a/d\to0$ under the hypotheses of (2) by (3). When $T=O(\ln m)$, the bound $d\le10T$ shows that $r=o(d)$ implies $rH=o(\ln m)$ as well.

The proof after (3) applies to $A+\beta A$ for any $\beta\in\mathbb Q(\theta)^\times$ preserving the neutral moduli, with $M=[L+\beta L:L]$, $`s=\ln|A|/m`$ and $`T=\ln(|A+\beta A|/|A|)`$. It only needs (3) and the displayed range of $s$. The stride and the prime enter through the lift.
