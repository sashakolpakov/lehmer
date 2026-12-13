# How much binary growth a periodic quotient with small local kernels can carry

There are reciprocal irreducible unit polynomials $G$ of degrees $d\to\infty$ for which, over **every** residue characteristic and for every nonzero scalar $c$ in its algebraic closure,
```math
       \deg\gcd(\bar G,T^t-c)\le 2\sqrt{3t}+3\qquad(t\ge1).              \tag{1}
```
The degrees include all root multiplicities. Thus a multiplicative coset test of period $o(d^2)$ captures a vanishing proportion of the degree, uniformly even when the prime varies. Nevertheless a single period $N=d+6$ gives a finite additive quotient with at least $2^{N-O(\log N)}$ distinct binary sums throughout the family. On a positive-density subsequence the first $N-2\log_2N-O(1)$ positions can be chosen consecutively with all their subset sums distinct in this quotient. At that same period the kernel dimension modulo any single prime is at most three. The full invariant factors below account for this difference.

Take $f=T^3-T-1$, $g=T^3 f(1/T)=1-T^2-T^3$ and integers $N>7$ congruent to six modulo $2520$. Set
```math
        G_N=\frac{T^N f-g}{(T-1)\Phi_{30}},\qquad d=N-6.
```
The Coxeter polynomial at parameter $N+2$ has cyclotomic factor $\Phi_{30}$ and a single irreducible Salem factor $G_N$. Its positive exterior root $\beta_N$ tends from below to the plastic number $\theta$ satisfying $\theta^3=\theta+1$. The cyclotomic classification uses $N+2\equiv8\pmod{360}$ and the spherical polynomial at index eight. [Gross, Hironaka and McMullen, Theorem 1.1 and Corollaries 1.2–1.4](https://people.math.harvard.edu/~ctm/papers/home/text/papers/en/en.pdf) · [Earlier use of the same family for small trace prime ideals](../../research/lehmer-mahler-measure/a-mahler-lower-bound-from-pooled-signed-residue-orders.md#a-subplastic-salem-family-without-any-small-trace-prime-ideals)

## A relation among two small exponents

Put $U=\lceil\sqrt{t/3}\rceil$. Among the residues $0,N,\ldots,UN$ modulo $t$ two coincide or have circular distance at most $t/(U+1)$, by summing the gaps. Thus $uN=ht+r$ with $1\le u\le U$ and $|r|\le t/(U+1)$. Work in the quotient by the gcd in (1), where $T$ is invertible and $T^N f=g$. There
```math
         T^{\max(0,-r)}g^u-c^h T^{\max(0,r)} f^u=0 .
```
This polynomial is nonzero in every characteristic. Indeed $f+g=-T(T+1)$ and $f$ is nonzero at zero and at $-1$ in every characteristic. Thus $f,g$ are coprime and any root of $f$ is a nonzero point where the displayed polynomial is nonzero. Its degree is at most $3u+|r|$, proving (1) without passing to distinct geometric roots. At $t=N,c=1$ simply use $u=1,r=0$ to obtain the bound three.

The argument works for any rational function $g/f$ of bounded degree whose reduction has a zero or pole away from zero and infinity. The square-root dependence for the general argument is sharp. In characteristic two take $T^D-T-1$ with $D=2^j$. Its distinct roots satisfy $z^D=z+1$ and $z^{D^2}=z$. The gcd with $T^{D^2-1}-1$ has degree $D$. This sharpness example concerns the general rational-function bound.

## The entire periodic quotient

Put $s=N/2$. Define integers $u_0=0$, $u_1=1$, $u_{j+2}=-3u_{j+1}-4u_j$ and set $A=|u_s|/5$. Then, as finite abelian groups,
```math
 \mathbb Z[T]/(G_N,T^N-1)
     \ \simeq\ \mathbb Z/(N-7)\mathbb Z\ \oplus\ (\mathbb Z/A\mathbb Z)^2.      \tag{2}
```
To compute its order put $Q=2T^2+3T+2$, so that $f-g=(T-1)Q$. At any nontrivial $N$-th root of unity the quotient $(T^Nf-g)/(T-1)$ equals $Q$. At one its value is $7-N$. Also $Q(1)=7$ and $|\mathop{\mathrm{Res}}(\Phi_{30},T^N-1)|=25$, since the primitive thirtieth roots raised to the power $N\equiv6\pmod{30}$ give the four primitive fifth roots twice each. The roots of $Q$ are $\lambda=(-3+\sqrt{-7})/4$ and $\bar\lambda=\lambda^{-1}$. They have modulus one and are nonintegral, so neither is a root of unity. The usual product for the resultant gives the group order
```math
       \frac{N-7}{175}\,2^N|1-\lambda^N|^2=(N-7)A^2 .                \tag{3}
```
Indeed $b=2\lambda$ and $\bar b$ are the roots of $X^2+3X+4$, so $b^s-\bar b^s=(b-\bar b)u_s$ and $|b-\bar b|^2=7$.

The order (3) is prime to $2,5,7$. The sequence $u_s$ is odd for $s\ge1$. At five use $u_3=5$ and write $s=3j$ with $5\nmid j$. In the ring of integers of $\mathbb Q(\sqrt{-7})$, $b^3\equiv\bar b^3\pmod 5$, and the quotient of their $j$-th power difference by their difference is congruent to $j\bar b^{3(j-1)}$, a unit modulo five. Hence $5$ divides $u_s$ exactly once. Modulo seven the recurrence gives $u_s\equiv s(-3/2)^{s-1}\pmod7$, also nonzero here. Finally $N-7$ is prime to these three primes.

For any other prime $\ell$, work over $\mathbb Z_\ell$. The factor $\Phi_{30}$ is invertible modulo $T^N-1$ by its resultant. Write $V=(T^N-1)/(T-1)$, so $P=(T^Nf-g)/(T-1)=Vf+Q$. In the quotient by $P,T^N-1$ we have $(T-1)Q=0$. Since $Q(1)=7$ is a unit, the Chinese remainder theorem splits the quotient into the pieces obtained by imposing $T=1$ and $Q=0$. The former gives $\mathbb Z_\ell/(N-7)$. For the latter take $R=\mathbb Z_\ell[T]/(Q)$, free of rank two. Both $T$ and $T-1$ are units in $R$. The ideal of $P,T^N-1$ in it is therefore $(T^N-1)$ since $P=Vf$. Write $\bar T=T^{-1}$. The identity
```math
           T^N-1=T^s (T-\bar T)u_s/2^{s-1}
```
in $R$ and $(T-\bar T)^2=-7/4$ show that this ideal is $(u_s)$. These local descriptions, together with (3), give (2). This also identifies the projection onto the quadratic summand with evaluation in $(\mathbb Z/A\mathbb Z)[T]/(Q)$, using that $Q$ has invertible leading coefficient there.

## Binary sums that already separate in the quadratic summand

If a nonzero signed word $W$ of degree less than $m$ vanishes in that quadratic summand, then
```math
          A^2\mid \mathop{\mathrm{Res}}(Q,W),\qquad
          0<|\mathop{\mathrm{Res}}(Q,W)|\le 2^{m-1}m^2.
```
For each prime power in $A$, multiplication by $W$ on the rank-two quadratic order is divisible by that prime power, so the determinant is divisible by its square. The resultant differs from that determinant by an invertible power of two locally. Over the complex numbers it equals $2^{\deg W}|W(\lambda)|^2$. Both conjugates are on the unit circle and a signed word has leading coefficient $\pm1$, so it cannot vanish at the nonintegral $\lambda$. This proves injectivity of all binary sums on the first $m$ sites whenever $2^{m-1}m^2<A^2$.

The irrational rotation by $\lambda^{2520}$ is equidistributed on the unit circle. A positive proportion of $N$ in the stated progression therefore satisfy $|1-\lambda^N|\ge1$. For them $A^2\ge 2^N/175$. Taking $m=\lfloor N-2\log_2 N-8\rfloor$ gives the asserted binary growth. For all sufficiently large $N$ the fixed algebraic number $\lambda$ satisfies $|1-\lambda^N|\ge N^{-C}$ with a fixed effective $C$, by the linear-forms estimate applied to $N\log\lambda-2j\log(-1)$ with the nearest multiple of $2\pi i$. Thus $m=N-O(\log N)$ consecutive positions give distinct sums for every sufficiently large $N$ in the progression. [Baker–Wüstholz bound on the unit circle, Theorem 5 and its corollary](https://www.cs.ox.ac.uk/people/james.worrell/simple-eff.pdf#page=11)

As an elementary numerical check on (2), the same Smith computation works before removing any further cyclotomic factors at indices $N\equiv6\pmod{30}$ with $7\nmid N$. Direct integer Smith reduction at $N=36,66,96,156$ gives the predicted invariants, for instance $16983,492507$ at $N=36$.

Every surjective additive homomorphism from the quadratic summand to the cyclic group $\mathbb Z/A\mathbb Z$ has kernel of size $A$. The distinct words just counted therefore produce at least $2^m/A\gg A/N^2$ different sums in **each** such cyclic projection. Indeed $A^2\le4\cdot2^N/175$ by (3). These projected site lists are explicit recurrence sequences satisfying $2x_{j+2}+3x_{j+1}+2x_j=0$ modulo $A$, with any two initial values that generate the cyclic group. On the indicated subsequence $\log_2 A=N/2+O(1)$. The shattering bound for binary representatives now gives a set of at least $(q-o(1))N$ positions with all subset sums distinct in each cyclic projection, where $0<q<1/2$ satisfies $-q\log_2 q-(1-q)\log_2(1-q)=1/2$. The set can depend on the projection. [Counting dissociated subsets by shattering](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum)

## At the prime-field width

On the original schedule $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2n\rfloor$, each fixed $G_N$ gives arbitrarily large prime reductions $x$ of order greater than $\sqrt p/\ln p$. Primes splitting in its fixed normal closure have positive density. The product of the nonzero norms of $\beta_N^j-1$ through $j\le\sqrt{2X}/\ln X$ has logarithm $O_N(X/(\ln X)^2)$ and removes only $O_N(X/(\ln X)^3)$ primes in $(X,2X)$. At every surviving prime large enough for this fixed $N$, nonzero signed resultants on $a$ positions are bounded by $a^d M(G_N)^{a-1}<p$, so the entire native collision partition agrees. [Prime-field transfer and growth of orders](realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md)

For all large $N$ we have $\beta_N^2>(1+\sqrt5)/2$ and $\beta_N^3>2$. Every second position passes the weighted cap, since a signed equality with newest coefficient one at ratio at least the golden ratio must use the preceding coefficient with sign minus. Splitting a fiber by whether it uses the newest position then bounds its full weight by the two half-weight branches. Every third position has distinct sums by geometric domination. [Weighted two-branch argument](a-periodic-weighted-subset-of-the-degree-ten-power-list.md#a-direct-strengthening-of-the-two-branch-argument)

Choose the reducing primes successively so that $d/a\to0$. The strict order cutoff also gives $\varphi(\mathop{\mathrm{ord}}_p(x))/(n d)\to\infty$ after increasing the primes, since $\varphi(r)\ge\sqrt{r/2}$. Thus reciprocal symmetry, large order, low relative degree, and small kernels at every short auxiliary period can all coexist with a weighted fraction at least one half. The explicit large finite quotient in (2) uses the information from all prime powers together. The uniform fraction for arbitrary eligible multipliers remains open.
