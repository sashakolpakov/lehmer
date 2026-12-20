# The number of random equations needed to separate the powers

Use the same binary word in $h$ equations. Each equation keeps a random half of the positions, with independent fair decisions over positions and equations. For a list $g_0,\ldots,g_{n-1}$ and the resulting binary matrix $A$, put

~~~math
    Y_A(x)=\left(\sum_{i=0}^{n-1} A_{ji}g_i x_i\right)_{1\le j\le h},
 \qquad
    N_k(A)=\#\{z\in\{-1,0,1\}^n:Y_A(z)=0,\ |\mathop{\mathrm{supp}}z|=k\}.
~~~

Thus $N_k>0$ means there are two binary words a Hamming distance $k$ apart giving the same readings. Each signed difference is counted just once.

## A criterion at every prime

Take $n=\lceil\log_2 p\rceil$, $g_i=x^i$ in the prime cycle, with $\mathop{\mathrm{ord}}_p(x)\ge n$. Define $\gamma$ to be the least log Mahler measure of a nontorsion algebraic unit of degree at most $n/20$ reducing to $x$, capped at $1/100$, including when the class is empty. Write $\eta_h=(\ln\ln h)/\ln h$. For each fixed $v>0$, uniformly at all these inputs and all sufficiently large $h$,

~~~math
  \boxed{\displaystyle
    \frac1n\ln\mathbb E\sum_{k=0}^n v^k N_k(A)
        \le (\ln(1+2v)-h\gamma)_+ +O_v(\eta_h).}                      \tag{1}
~~~

Here $u_+=\max(u,0)$. For fixed $\delta>0$ and $h\gamma\ge\ln3+\delta$, choose $v>1$ with $\ln(1+2v)<\ln3+\delta$. Then

~~~math
   \Pr\left(\max\{k:N_k(A)>0\}\ge l\right)
                    \le \exp(C_\delta n\eta_h-l\ln v).
~~~

Delete the support of one longest return. All binary sums on the remaining positions are distinct as vectors of $h$ readings, since a disjoint nonempty return could be added. In particular with $h\to\infty$ above this threshold, $o(n)$ deletions suffice with probability tending to one as $n\to\infty$. By the [degree and order bound (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle), $h=\lceil C(\ln n/\ln\ln n)^3\rceil$ rows suffice unconditionally at all large primes.

Uniform exponential growth of the ordinary binary sums is equivalent to the following assertion.

> There is one fixed integer $h$ such that at every sufficiently large eligible input there are $h$ binary masks for which every simultaneous signed return has fewer than $n/2$ nonzero entries.

Indeed the assertion gives a dissociated complement of size greater than $n/2$ for the combined readings. If the log ordinary binary count is $S$, each row has at most $e^S$ readings, so $h S\ge(n/2)\ln2$. Conversely suppose $S\ge a n$ uniformly. Every nontorsion unit $\beta$ of log measure $H<1/100$ has reductions to prime fields of unbounded size. Indeed for its minimal polynomial $P$, any proposed finite list of primes is avoided by the prime divisors of $P(t)$ for large $t$ divisible by them all, since $P(0)=\pm1$. At these reductions of order $r$, the nonzero norm of $\beta^r-1$ is divisible by $p$, so $\ln p\le d\ln2+rH$, where $d$ is the degree. Thus $r\ge n$ eventually. At the unit the log binary count is at most $nH+d\ln(C n)$ by the packing argument below. Reduction can only decrease the count. Sending $n\to\infty$ at the fixed unit gives $H\ge a$. Hence $\gamma\ge\min(a,1/100)$ and (1) with $v=2$ and a sufficiently large fixed $h$ gives the assertion with exponentially small failure probability.

### Passing from a small determinant to the local cutoff

Use the [lattice notation and generating function (5)](random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-generating-function-of-simultaneous-returns). For the full interval $F$ and all sufficiently small absolute $s>0$,

~~~math
                         B_s(F)\ge n\min(s,\gamma).                  \tag{2}
~~~

Take the largest-rank minimizer $M$. If nonzero let its active set have $m$ sites, with active codimension $k$. Then $\ln\det M\le ms$ and $k\ll ms/\ln(1/s)$ by [the active estimate](random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side). The [projected cube bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives log binary support on these sites at most $2\ln\det M+k\ln2\le m(\ln2)/68$ for $s$ small enough. By [the common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection), all relations in the full-interval minimizer at a threshold at least nine vanish at a nontorsion unit of degree at most $n/20$ reducing to $x$. This includes $M$ by nesting.

For a unit of log measure $H$, every rank-$`r`$ lattice of relations has $\ln\det M\ge rH$. In fact take an integral echelon basis with increasing highest positions. On orthogonalizing in this order each residual is divisible over the reals by the monic minimal polynomial, with leading coefficient a nonzero integer. The coefficient norm is at least the Mahler measure by Parseval and Jensen, hence at least $e^H$. Multiply the norms. Since $H\ge\gamma$, this proves (2), also immediate for $M=0$. Taking $s=\ln(1+2v)/h$ proves (1).

## Exact rates when the single sum has small growth

Take nontorsion algebraic units $\beta$ with $H=\ln M(\beta)\to0$ and degree $d$, and widths $n$ satisfying $d\ln(3n)=o(nH)$. Use $g_i=\beta^i$. The conclusions apply also to their reductions in any $n$-bit prime. This includes the [selected prime inputs forced by failure of uniform growth](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement), where $S\sim nH$.

Let $h\to\infty$, $hH\to c\in[0,\infty)$, $k/n\to\rho\in(0,1]$. Define

~~~math
   J(q)=-q\ln q-(1-q)\ln(1-q)+q\ln2,\qquad q_0=1-e^{-c},
~~~

using $0\ln0=0$. Put

~~~math
       I_c(\rho)=
       \begin{cases}
         \rho\ln((e^c-1)/2),&0<\rho\le q_0,
          \\ c-J(\rho),&q_0<\rho\le1 .
       \end{cases}
~~~

The first case is empty at $c=0$. Then

~~~math
 \boxed{\begin{aligned}
       n^{-1}\ln\mathbb E N_k(A)&\longrightarrow -I_c(\rho),
    \\ n^{-1}\ln\Pr(N_k(A)>0)&\longrightarrow -(I_c(\rho))_+ .
 \end{aligned}}                                                       \tag{3}
~~~

There is an additional conclusion for a uniform $k$-set $K$. Let $N_K$ count returns with support exactly $K$. In probability over $K$, with $\mathbb E_A$ and $\Pr_A$ referring only to the independent masks,

~~~math
 \boxed{\begin{aligned}
       n^{-1}\ln\mathbb E_A N_K(A)&\longrightarrow \rho\ln2-c,
    \\ n^{-1}\ln\Pr_A(N_K(A)>0)&\longrightarrow -(c-\rho\ln2)_+ .
 \end{aligned}}                                                       \tag{4}
~~~

Thus deciding on a typical support in advance changes the rate. A zero exponent in a probability statement permits a probability tending to zero subexponentially.

### Two separation thresholds

The largest binary fiber has log size $n\max(\ln2-c,0)+o(n)$ with probability tending to one. The same formula holds with $\ln b$ in place of $\ln2$ for any uniformly bounded integer alphabets of common size $b$ (translate each to start at zero), even chosen after seeing $A$. The log support and every Rényi entropy of nonnegative order are $n\min(c,\ln b)+o(n)$ for independent uniform digits. In contrast, the mean number of signed returns including zero has log $n\max(\ln3-c,0)+o(n)$. These conclusions follow from the [largest fiber and generating function estimates](random-binary-masks-recover-the-lattice-cost-for-every-list.md) as detailed below.

For $c>\ln3$, (3) gives exponential suppression of every return of size at least $\epsilon n$ for each fixed $\epsilon>0$. For $c\le\ln3$, already $k=\lfloor2n/3\rfloor$ has probability $e^{-o(n)}$ of a return. More precisely, for $0<\rho<1$,

~~~math
 \lim_{n\to\infty}\frac1n\ln\Pr(\exists k\ge\rho n:N_k>0)
                     =-\min_{\rho\le u\le1}(I_c(u))_+ .
~~~

This follows by retaining a minimizing size and, in the opposite direction, bounding the union by $n+1$ times its largest term and taking subsequences.

### Upper bounds and the coefficient problem

Reduction preserves all the equalities here. A nonzero value of a polynomial with coefficients bounded by a fixed $B$ at $\beta$ has absolute norm at most $(Bn)^d e^{nH}<p$ eventually. It cannot reduce to zero. Also a prefix of length $m\le n$ gives at most $\exp(mH+d\ln(C_B n))$ different readings with such coefficients. In each embedding with conjugate $z$ the absolute value is at most $Bn\max(1,|z|)^m$. Partition the real intervals and complex disks into pieces of diameter less than one, using one embedding per complex pair. Two different readings in the same product cell would have a nonzero difference of absolute norm less than one.

Work at the unit. For any $I$, the echelon argument gives $B_s(I)\ge |I|\min(s,H)$. Thus the largest fiber upper bound follows from (1) of the random mask theorem. Conversely each row takes at most $\exp(nH+o(nH))$ values by packing. Multiplying over the rows gives the matching log support upper bound, and hence all the entropy assertions. The lower bound on the mean signed count will follow from (3) at $\rho=2/3$ and the empty word. For the upper bound and every fixed $v>0$ we have

~~~math
             n^{-1}\ln\mathbb E\sum_k v^k N_k(A)
                   \le (\ln(1+2v)-c)_++o(1) .
~~~

This gives the upper bounds in (3), since

~~~math
       I_c(\rho)=\sup_{v>0}
                  \{\rho\ln v-(\ln(1+2v)-c)_+\}.
~~~

For $\rho\le q_0$ use $v=(e^c-1)/2$. Above $q_0$ use $v=\rho/(2(1-\rho))$, taking $v\to\infty$ after the limit for $\rho=1$. We next recover a single coefficient and the probability of its being positive. The lower bound must account for the corner at $q_0$.

## Supports balanced on the recorded sets

Use a prefix of length $m$ with $m/n$ tending to a positive constant, and suppose $k/m\to q\in(0,1]$. We will prove a moment estimate for two families of supports in this prefix. In the first we allow a proportion $1-o(1)$ of the $k$-sets. In the second we allow just one $k$-set, chosen arbitrarily from that first family. Write $N$ for the number of returns with one of the allowed supports, and set

~~~math
        a=J(q)\quad\text{in the first case},\qquad
        a=q\ln2\quad\text{in the second case}.
~~~

Then in either case, uniformly over the choices in the second,

~~~math
   \begin{aligned}
      \ln\mathbb E_A N &=m(a-c)+o(m),
      \\ \ln\mathbb E_A N^2 &\le m(a-c)+m(a-c)_++o(m).
   \end{aligned}                                                       \tag{5}
~~~

To specify the family, use the [recording procedure](random-binary-masks-recover-the-lattice-cost-for-every-list.md#recording-the-columns-that-restrict-the-other-choices) for $r=1,2$ ternary words, zero anchor and all letters allowed. We give the details of the changes needed for a prescribed size. Choose a fixed $C>2\ln 3+2c+2$. Discard arrays with $W_F\le e^{-Cm/h}$, using the prefix as $F$. In either moment they contribute at most $\exp((2\ln3-C)m)$ in total. Use the same threshold $\tau=(\ln h)^4/h$ to record columns. There are $O_C(m/(\ln h)^4)$ recorded columns. The number of records, including the actual letters there, is $\exp(o(m))$ by the binomial estimate.

For each possible record form all the branching sets $U_j$ as in that proof, using the full ternary alphabet before any support restriction. This gives a deterministic family of $\exp(o(m))$ sets, independent of both the realized masks and the choice of the support. Call a $k$-set $K$ balanced when for every one of these sets

~~~math
               \left||K\cap U_j|-\frac{k}{m}|U_j|\right|\le\epsilon_m m
~~~

for some common $\epsilon_m\downarrow0$ sufficiently slowly. A proportion $1-o(1)$ of all $k$-sets is balanced. For example, sample independently at density $k/m$ and condition on total size $k$, an event of probability at least $1/(m+1)$. The independent bounded-variable tail bound and a union bound suffice. Use the balanced sets as the first family.

### A lower bound for each support

For each $k$-set, average the one-row probability of a zero reading over independent uniform signs on its sites. After averaging also over the row, the site law has probabilities $1/4,1/2,1/4$ on $-1,0,1$. The result is therefore a collision probability of two independent binary sums. By packing and Cauchy–Schwarz it is at least $\exp(-mH-o(nH))$. Apply Jensen to the $`h`$th power of the one-row probability **before** summing over the signs. The mean number of signings satisfying all the equations is at least $2^k e^{-mc-o(m)}$ at every support. The number of allowed supports and Stirling's formula give the lower bound in (5).

### An upper bound for both moments

At each record the [entropy charge for the branching levels](random-binary-masks-recover-the-lattice-cost-for-every-list.md#charging-each-branching-level) with $D=2$ applies using $s=H$ in the scalar bound, since $H=O(1/h)$. The contribution per array is at most

~~~math
                     W_F^h\le \exp\left(-c\sum_j |U_j|+o(m)\right)
~~~

by $B_H(U_j)\ge H|U_j|$. The bounds are uniform over all records.

The zero column is always admissible outside the recorded sites. As a result, the first word must be zero off $U_1$ except at recorded sites. Its balanced support and $q>0$ imply $|U_1|=m-o(m)$ whenever an array is possible.

Given the earlier words and the record, the next word is forced off $U_j$. On $U_j$ it has at most $\exp(a|U_j|+o(m))$ choices. Indeed for one prescribed balanced support it has at most $2^{q|U_j|+o(m)}$ sign choices there. For the full balanced family sum $\binom{|U_j|}{l}2^l$ over $l=q|U_j|+o(m)$. Continuity of $J$ gives the stated bound when $|U_j|$ is comparable to $m$, and the trivial $3^{|U_j|}$ handles smaller sets. These errors are uniform by passing to subsequences of $|U_j|/m$.

Multiplying the counts and the probability bound charges $m(a-c)+o(m)$ at the first level and at most $m(a-c)_++o(m)$ at the second. The number of records and the discarded contribution preserve both estimates, proving (5).

## Recovering the exact size

Cauchy–Schwarz gives $\Pr_A(N>0)\ge(\mathbb E_A N)^2/\mathbb E_A N^2$. Together with (5) and the trivial upper bound this gives

~~~math
                    \ln\Pr_A(N>0)=-m(c-a)_++o(m).
~~~

Taking $m=n$ in the case of one prescribed balanced support proves (4). For (3) choose the first family and take

~~~math
           m=\begin{cases}
              \lceil k/q_0\rceil & k/n\lt q_0,
              \\ n & k/n\ge q_0 .
              \end{cases}
~~~

The first case can only occur when $q_0>0$. Here $q=\max(\rho,q_0)$ and $m/n\to\rho/q$. Every return counted in this prefix extends by zeros to the full list. Since

~~~math
         \frac{\rho}{q}(c-J(q))=I_c(\rho),
~~~

both lower bounds match the upper bounds exactly. The shortened prefix supplies the linear part of the coefficient rate.

For the uniform growth problem the unresolved step is to replace the growing number of rows in the all-prime result by a fixed number. The coefficient calculation describes a precise obstruction if small-measure units exist. It does not exclude those units.
