# Ordinary sumset growth and a strict saving for two rows

## The threshold for counting the whole support

Let $p$ be a prime of bit length at least $m$, and take $`y,z\in\mathbb F_p^\times`$. Write

~~~math
   B=\sum_{i=0}^{m-1}\{0,y^i\},\quad
   S=\ln|B|,\quad J=\ln|B+zB|,\quad
   s=S/m,\quad L=\ln(1/s),\quad
   u=\ln\sqrt 2,\quad v=u+L/2 .
~~~

There is no prefix assumption or order restriction. For a list $`g=(g_i)_{1\le i\le n}`$ use its integral relation lattice and the costs

~~~math
       \Lambda=\{c\in\mathbb Z^n:\textstyle\sum_i c_i g_i=0\},
       \qquad
       K_a(g)=\min_{M\subseteq\Lambda}
           \{\ln\det M+a(n-\mathrm{rank}\,M)\}\qquad(a\ge0).
~~~

Here the minimum is over sublattices of any rank, with Euclidean covolume in the span and determinant one at rank zero. Write $`K_a^{(1)}`$ for the list of the first $m$ powers of $y$ starting at one and $`K_a^{(2)}`$ for the concatenation of that list and its multiple by $z$. Repeated entries retain separate coordinates. Write $b\cdot A$ for the sum of $b$ copies of a set and $zA$ for scalar multiplication.

**Theorem.** For sufficiently small $s$, put $E=S(\ln L)/L$. Uniformly for every integer $b\ge1$,

~~~math
   \boxed{\begin{aligned}
    \ln|b\cdot B| &= K^{(1)}_{v+\ln b}+O(E),
    \\ \ln|b\cdot(B+zB)| &= K^{(2)}_{v+\ln b}+O(E).
   \end{aligned}}                                                    \tag{1}
~~~

In particular

~~~math
   \begin{aligned}
      K_v^{(2)}-K_v^{(1)}&=J-S+O(E),
      \\ 2K_v^{(1)}-K_v^{(2)}&=2S-J+O(E).
   \end{aligned}                                                     \tag{2}
~~~

Thus $J\le (2-\epsilon)S$ gives a strict saving $`K_v^{(2)}\lt 2K_v^{(1)}`$ for all sufficiently small $s$ depending only on $\epsilon>0$. Also

~~~math
          K_v^{(1)}=\ln|12\cdot B|+O(E)=S+O(E).
~~~

This last comparison holds without using any mixed sumset. Indeed every fixed number of copies changes the log count by at most $`O_b(E)`$, as follows also from the codimension bound below.

The proof first counts the points in a projected cube by varying the means of independent bits. Distinct projected points may still have the same residue. The extra cost of this identification is measured by a second lattice minimum. We give a direct fiber bound for the saving as well.

## The low threshold activates every coordinate

Work on either list, with $n=m$ or $n=2m$. Use $`K_a`$ for its cost, $`M_a`$ for the minimizer of greatest rank, and $`k_a`$ for its codimension. Under inclusion of lists by padding and increase of threshold the minimizing lattices are nested. This follows by testing the intersection and sum of the minimizers and using the determinant inequality from orthogonal projection, as in [the minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). For the same threshold any two minimizers have a minimizing sum, giving uniqueness at greatest rank.

By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) on the single row and the trial consisting of two copies for the joint list,

~~~math
                    K^{(1)}_u\le48S,\qquad K_u\le96S .
~~~

In particular $`M_u`$ is saturated in $\mathbb Z^n$. Indeed its index in its saturation divides $p$ by primitivity in $\Lambda$ and is at most $`\det M_u\le e^{96S}\lt p`$ for sufficiently small $s$. We do not require saturation at higher thresholds.

Take $`a_0=1000s\lt u`$. The first length $l$ of a single row with a nonzero minimizer at $`a_0`$ satisfies $`(l-1)a_0\le48S`$. Here the cost is nondecreasing with length, by intersecting a trial lattice with the old coordinate space. If the rank drops, the additional determinant factor is at least one by the nonzero integer coordinate. The cost bound also ensures the existence of $l$. Thus $l\le m/2$ for small $s$. Both ends occur in the minimizer at $l$. Otherwise deletion of an unused end gives a nonzero lattice of cost per rank at most $`a_0`$ in length $l-1$, contradicting the greatest-rank convention. In this comparison cost per rank means $`\ln\det M/\mathrm{rank}\,M`$.

All translates of that lattice within either row embed in $`M_{a_0}`$, since multiplication by a nonzero residue preserves relations. They use every coordinate. For a used coordinate, intersecting $`M_{a_0}`$ with its zero hyperplane leaves a rank-one orthogonal quotient of length at most $`e^{a_0}`$ by minimization. The generator has nonzero integral coordinate there. Consequently the squared length of the projection of the coordinate vector onto the span of $`M_{a_0}`$ is at least $`e^{-2a_0}`$. For $`a\ge a_0`$, let $`P_a`$ project orthogonally off the span of $`M_a`$. We obtain

~~~math
      \max_i\|P_a e_i\|^2\le 1-e^{-2a_0}\le 2000s,
        \qquad k_a\le k_{a_0}\ll S/L .                               \tag{3}
~~~

Indeed the projected integer lattice for $`P_{a_0}`$ has determinant the reciprocal of the covolume of the saturation of $`M_{a_0}`$, by completing a basis. Any independent $`k_{a_0}`$ projected columns therefore have volume at least $`1/\det M_{a_0}`$, and at most $`(2000s)^{k_{a_0}/2}`$. This proves (3) since $`\ln\det M_{a_0}\le96S`$. In particular the costs increase by at most $O(S/L)$ per unit increase of threshold above $`a_0`$.

## Many projected values near any admissible mean

Put $`P=P_u`$, $`V=\mathrm{im}\,P`$, $`d=\dim V=k_u`$, and $a=v+\ln b$. Here $d\ge1$ because $`M_u`$ is saturated and the list has a nonzero entry. For the digit words $`X\in\{0,\ldots,b\}^n`$ center their projections at $P(b\mathbf1/2)$. We claim that at least

~~~math
                      \exp(K_u+ad-O(E))                              \tag{4}
~~~

different projections occur inside the ball of radius $2e^a\sqrt d$ about this center.

First consider any $h\in V$ with $`\|h\|_\infty\le b/4`$. Use independent digits of means $`b/2+h_i`$ and variance at most $1/2$ each. For $b=1$ take a bit with the indicated bias. For $b\ge2$, use a fair bit plus an independent random rounding of $`b/2+h_i-1/2`$ to adjacent integers of the same mean. This last quantity belongs to $[0,b-1]$.

Every projected atom has probability at most

~~~math
                            \exp(-K_u+O(E)).                         \tag{5}
~~~

Indeed equality of projections implies equality of readings since $`M_u`$ is saturated. At phase $\theta$ the absolute characteristic function of each digit is at most $\exp(-(3/16)(1-\cos\theta))$ by the bit factor. Fourier inversion bounds the largest atom of the reading by the average product of these majorants over characters. Apply the [arbitrary-list scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/s\rfloor$ and threshold $\sqrt s$. Its parameter $(\ln\lfloor1/s\rfloor)^{-6}$ is below $3/16$ for small $s$, so its bound applies by monotonicity. The negative log probability is at least $`(1-O((\ln L)/L))K_{\sqrt s}`$. By (3), $`K_{\sqrt s}=K_u+O(S/L)`$, which proves (5).

The expected squared Euclidean distance of the projection from its mean $P(b\mathbf1/2)+h$ is at most $d/2$, by independence and $`\mathrm{tr}\,P=d`$. Thus the ball of radius $\sqrt d$ about this mean contains at least $`\tfrac12\exp(K_u-O(E))`$ different projected values.

To obtain many disjoint balls use the section

~~~math
                  U=\{h\in V:\ \|h\|_\infty\le b/4,
                                      \ \|h\|_2\le e^a\sqrt d\}.
~~~

It has $d$-volume at least $\exp(ad-O(d\ln L))$. To see this take a centered isotropic Gaussian on $V$ of variance $\sigma^2=e^{2a}/(10^9L)$ in each orthonormal direction. For its $`i`$th ambient coordinate divided by $b$ the variance $`r_i`$ satisfies

~~~math
          r_i=\sigma^2\|P e_i\|^2/b^2\le 4\cdot10^{-6}/L,
            \qquad \sum_i r_i=2d/(10^9 s L).
~~~

The probability of leaving the corresponding strip is at most $`2\exp(-1/(32r_i))\ll s^2 r_i`$, with zero loss when $`r_i=0`$. This follows by bounding half the exponent using the maximum variance and absorbing the other half into a constant times $`r_i`$. The [Gaussian rectangle inequality](../2026-12-20/the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md#the-gaussian-on-the-projected-torus) now gives probability at least $e^{-d}$ for all strips together for sufficiently small $s$. The probability of exceeding the norm cutoff is at most $2^{d/2}\exp(-10^9Ld/4)$ by the Gaussian exponential moment. Bounding the density by $(2\pi\sigma^2)^{-d/2}$ proves the volume claim.

Take a maximal set of points in $U$ at pairwise distance greater than $2\sqrt d$. The balls of radius $2\sqrt d$ cover $U$ and each has volume at most $C^d$ by the Euclidean ball volume formula. The resulting balls of radius $\sqrt d$ are disjoint. Apply the preceding atom argument separately with each center. All the projected points counted lie in the required larger ball. This proves (4) since $d\ln L\ll E$.

## The cost of identifying projections

Set $\Gamma=P\Lambda$ in $V$. It is a full lattice since $\Lambda$ contains $p\mathbb Z^n$. For a lattice $D$ let

~~~math
          \Theta_D(t)=\sum_{x\in D}\exp(-\|x\|^2/(2t^2)).
~~~

For $a\ge u$ the following bound holds,

~~~math
                  \ln\Theta_\Gamma(e^a)
                       \le K_u+(a-u)d-K_a+O(d).                     \tag{6}
~~~

Indeed $`M_a`$ contains $`M_u`$. Let $`N=P M_a`$ of rank $r$. It is primitive in $\Gamma$ by optimality, and

~~~math
      K_a=\ln\det M_u+\ln\det N+a(d-r),
         \qquad K_u+(a-u)d-K_a=ar-\ln\det N .
~~~

In particular $N$ minimizes the cost at $a$ in $\Gamma$, since any projected sublattice can be lifted together with $`M_u`$. Both $`e^a N^*`$ and the orthogonal quotient $(\Gamma/N)/e^a$ are weakly stable, meaning every sublattice has determinant at least one. This follows by comparing with kernels of orthogonal quotients of $N$ and extensions of $N$, respectively. Here the dual is taken in the span.

By the [weakly stable Gaussian estimate and the orthogonal quotient bound (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice), the logarithm of the theta sum of a weakly stable lattice at any fixed scale is at most a constant times its rank. Consequently

~~~math
 \Theta_\Gamma(e^a)\le \Theta_N(e^a)\Theta_{\Gamma/N}(e^a),
   \qquad
 \Theta_N(e^a)=\frac{(\sqrt{2\pi}e^a)^r}{\det N}
                         \Theta_{N^*}(1/(2\pi e^a)).
~~~

This gives (6), including $r=0$. A translate of a lattice has theta sum at most the centered one by Poisson summation.

All projections arising from the same residue belong to a translate of $\Gamma$. Within the ball of (4) there are at most $`\exp(2d)\Theta_\Gamma(e^a)`$ points of such a translate. Divide (4) by this upper bound and use (6). The log support of the digit reading is at least

~~~math
                    K_a+ud-O(E)\ge K_a-O(E).                         \tag{7}
~~~

This lower bound used disjoint neighborhoods of digit means in a small real section. The digit laws may differ between neighborhoods.

## The upper bound

Now project off $`M_a`$ itself, with $`k=k_a`$. The projected integer lattice has determinant the reciprocal of the covolume of the saturation $`M_a^0`$. One projection can yield at most $`[M_a^0:M_a]`$ different residues. All projections lie in a ball of radius $b\sqrt n/2$. The covering radius of the projected integer lattice is at most $\sqrt k/2$. Indeed choose $k$ independent projected columns and round the coordinates of a real vector in this basis independently to adjacent integers with their original means. The expected squared error is at most $k/4$ since each column has length at most one.

For $k>0$, adjoining disjoint Voronoi cells to the projected points and using the Euclidean ball volume formula bounds the log support by

~~~math
 \begin{aligned}
     \ln\det M_a+k\ln(Cb\sqrt{n/k})
            &\le K_a+\tfrac k2\ln(S/k)+O(k)
            \\ &\le K_a+O(E).
 \end{aligned}
~~~

Here $n\le2m$, $a=u+L/2+\ln b$ and $k\ll S/L$. For $k=0$ the index alone gives the upper bound. This proves (1) with an error independent of the size of the digit alphabet.

## A direct estimate at other thresholds

There is a second way to see the strict saving, using a single large fiber. For $a\ge u$ write

~~~math
    \Delta_a=2K_a^{(1)}-K_a^{(2)},\qquad d_a=k_a^{(1)}.
~~~

For $u\le a\le v$ we have

~~~math
   \boxed{\displaystyle
        \Delta_a\ \ge\ 2S-J-2d_a(v-a)-O(E).}                         \tag{8}
~~~

In fact $`\Delta_a`$ is nondecreasing, and its increase between $a$ and $v$ is at most $`2d_a(v-a)`$ by nesting and the slopes of the two costs. This proves (8) by (2).

For the direct fiber proof choose one binary representative per element of $B$. Some fiber of $(b,c)\mapsto b+zc$ on $B^2$ has at least $\exp(2S-J)$ pairs. Project both representatives off their respective copies of the single-row minimizer at $a$. The projections of the pairs remain distinct. Indeed at $a\le v$ the single-row determinant is at most $`\exp(K_u^{(1)}+(L/2)k_u^{(1)})\lt p`$ for small $s$, hence the minimizer is saturated. The projections lie in a translate of the projected joint relation lattice $\Gamma'$ in dimension $`2d_a`$, inside a ball of radius $\sqrt{m/2}$ about the projected center.

Apply the proof of (6) to $\Gamma'$ at threshold $c=v+(\ln L)/2$. The initial lattice is now the direct sum of the single minimizers at $a$, contained in the joint minimizer at $c$ by nesting. We obtain

~~~math
     \ln\Theta_{\Gamma'}(e^c)
      \le 2K_a^{(1)}+2d_a(c-a)-K_c^{(2)}+O(d_a)
      \le \Delta_a+2d_a(c-a)+O(d_a).
~~~

The ball costs at most $m/(4e^{2c})=O(S/L)$ in the logarithm of the count. Since $`d_a\ln L\ll E`$, this yields (8) independently of the proof by varying means.

For a sharper restriction when $`\Delta_a=0`$, use $u\le a\le v$. The saving is nonnegative by the direct sum trial and nondecreasing since $`k_c^{(2)}\le2k_c^{(1)}`$ at every threshold $c$. Thus $`\Delta_u=0`$. The scalar estimate used in (5) for fair bits gives $`J\ge K_u^{(2)}-O(E)=2K_u^{(1)}-O(E)`$. By the minor argument in (3) applied to the single row,

~~~math
  d_a(L-\ln 2000)\le k_{a_0}^{(1)}(L-\ln 2000)
               \le 2K_{a_0}^{(1)}\le 2K_u^{(1)}\le J+O(E).
~~~

Thus $`d_a\le (J+O(E))/L`$. Substitution in (8) yields

~~~math
     \Delta_a=0,\quad J\le (1+\delta)S,\quad 0\le\delta\le1
     \quad\Longrightarrow\quad
                 a\le u+\frac{\delta}{1+\delta}L+O(\ln L).          \tag{9}
~~~

For instance, if $J\le 5S/4$, at any fixed $`1/5<\theta\le 1/2`$ we obtain a strict saving at threshold $u+\theta L$ for sufficiently small $s$. For $J\le 3S/2$ one can likewise use any fixed $`1/3<\theta\le1/2`$. These bounds still allow equality at the fixed threshold $u$ when $J/S$ is very close to one.
