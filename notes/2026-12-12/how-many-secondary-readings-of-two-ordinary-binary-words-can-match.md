# How many secondary readings of two ordinary binary words can match

Let $p>m$ be an odd prime. Choose two independent fair binary polynomials $U,V$ of width $m$, put $W=U-V$, and fix $x\in\mathbb F_p^\times$. Write $\rho=\Pr(W(x)=0)$, $s=-\log\rho$, and $S_m(x)$ for the ordinary subset sums of the first $m$ powers. Then $\log |S_m(x)|\ge s$. All roots and divisibilities below are in characteristic $p$, including any roots in the algebraic closure.

Suppose that after seeing $U$ one specifies a list of $L$ distinct nonzero secondary marks, and on average a fraction $\theta$ of this list also gives matching readings when $U(x)=V(x)$. The list may use auxiliary randomness independent of $V$ conditional on $U$. Uniformly in the prime, mark and list rule,

```math
       \log|S_m(x)|\ \ge\ s\ \ge
       \ (\log2)\left\lfloor\min\left\{\frac{\theta L}{2},
                                \frac{\theta^2m}{64}\right\}\right\rfloor .
                                                                        \qquad(1)
```

For instance, when $`\mathop{\mathrm{ord}}_p(x)\ge m`$ the list may consist of $x,x^2,\ldots,x^m$. A fixed positive fraction of agreements averaged over these powers forces exponential growth of the *original* ordinary subset sums at $x$. Individual secondary marks may break some ordinary collisions. The previous exact-preservation criterion requires every collision to persist at each of its marks. [Exact collision-preserving marks](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md)

## Consecutive blocks at arbitrary roots

Fix $k\le m$ nonzero roots with multiplicities, in some finite extension of $\mathbb F_p$, and put $t=\lfloor m/k\rfloor$. Equality of two polynomials at this list means their difference vanishes to the prescribed multiplicity at each distinct root. The unconditional fair collision probability at the list is at most
```math
 A_{m,k}=\left[4^{-t}\binom{2t}{t}\right]^k
                   \le (k/m)^{k/2}.                                     \qquad(2)
```
For the probability that one fair word takes *any fixed* list of values and Hasse derivatives, the upper bound is
```math
 A'_{m,k}=\left[4^{-b}\binom{2b}{b}\right]^k
                \le (2\sqrt{k/m})^k,\qquad b=\lfloor t/2\rfloor.        \qquad(3)
```

Indeed take the additive target given by reduction modulo the product of the specified linear factors, counting repetitions, over the finite extension. On each consecutive block of $k$ power sites the $k$ columns are linearly independent over $\mathbb F_p$: a polynomial of degree below $k$ cannot have the required total zero multiplicity unless it vanishes identically, and shifting the block multiplies by a unit in this quotient. A uniform additive character of the target therefore restricts on each block to $k$ independent uniform $`p`$th roots of unity. The Fourier expression for the collision has one factor $|\cos(\pi a/p)|^2$ per bit, and that for an atom is bounded using $|\cos(\pi a/p)|$. Discard the unused last sites and apply Hölder to the $t$ block products. Each integral with power $2t$ factors into $k$ copies of $p^{-1}\sum_a|\cos(\pi a/p)|^{2t}=\binom{2t}t/4^t$, by the binomial expansion and $t<p$. At exponent $t$ bound the integrand by its version at $2b$. The estimates follow from $\binom{2b}b/4^b\le(b+1)^{-1/2}$. [Related four-test calculation at repeated roots](how-many-prime-cycle-multipliers-one-fair-reversal-collision-can-retain.md#four-independent-tests-against-one-list-of-roots)

## An average over the list

Let $N$ count the secondary agreements in the list specified from $U$. For a uniformly chosen $k$-sublist, conditioning on $U$ and its list bounds the chance of agreement by (3). Therefore
```math
 \rho\,
 \mathbb E\!\left[\left.\frac{\binom Nk}{\binom Lk}\,\right|\,W(x)=0\right]
                       \le A'_{m,k}.                                    \qquad(4)
```
For a predetermined list one can use $A_{m,k}$ instead, since the unconditioned comparison is then a collision of two independent words on that sublist. The same bounds hold for a list with repeated roots if $N$ counts common root multiplicities capped by the list multiplicities. Label the repetitions in a fixed order. A sublist sampled among the first common copies at each root prescribes multiplicities which the difference satisfies.

The integer function $j\mapsto\binom jk$, with value zero for $j<k$, has convex piecewise-linear interpolation since its successive differences are nondecreasing. Thus the conditional expectation in (4) is at least $\binom{\lfloor\theta L\rfloor}k/\binom Lk\ge(\theta/2)^k$ when $1\le k\le\theta L/2$. Choose $k$ as the integer in (1), treating zero separately. Then $A'_{m,k}\le(\theta/4)^k$, giving (1). More generally, using $N\ge u$ in (4) gives a probability upper bound $e^s A'_{m,k}\binom Lk/\binom uk$ for this conditional event at any $1\le k\le u$. Thus a slow original endpoint suppresses agreement on a fixed positive fraction of any prescribed $m$ secondary readings with exponentially high conditional probability.

## The complete modular gcd of a short and a long collision

Fix any nonzero polynomial $F$ over $\mathbb F_p$ of degree at most $D$ after stripping its initial monomial. It can be chosen from an independent first collision. For a second independent fair binary difference $W$ of width $m$ condition on $W(x)=0$. Let $g$ be the degree of its gcd with the stripped $F$, including multiplicities over the algebraic closure; use $\gcd(F,0)=F$. Sampling from the $D$ roots, or using their actual number when the degree is smaller, gives for $1\le k\le u\le\min(D,m)$
```math
 \Pr(g\ge u\mid W(x)=0,F)
         \le e^s\,\frac{\binom Dk}{\binom uk}
                         \left[4^{-\lfloor m/k\rfloor}
                                    \binom{2\lfloor m/k\rfloor}{\lfloor m/k\rfloor}
                         \right]^k .                                    \qquad(5)
```
Here (2) applies since $F$ is independent of both words of the second difference. Formula (5) covers nonsplit and repeated factors at every prime $p>m$. In particular for two independent width-$`m`$ collisions with the same mark, conditional on any nonzero first collision, the probability that their stripped gcd has degree at least $u$ is at most $\exp[s-c u^2/m+O(1)]$: take $D=m$ and $k=\lfloor u^2/(16m)\rfloor$. The zero first collision has conditional probability $2^{-m}e^s$.

A shorter first collision gives a stronger bound. Suppose $S=\log|S_m(x)|=o(m)$ tends to infinity, put $H=\log(m/S)$, and select any nonzero collision on at most $C S$ consecutive sites with fixed $C$. Such a difference exists already on $\lfloor S/\log2\rfloor+1$ sites by pigeonhole. Stripping the shift, its degree is at most $CS$. When $S/H\to\infty$, uniformly in this choice, for any fixed $\epsilon>0$ one has
```math
 \Pr\!\left(g\ge \left\lceil(2+\epsilon)\frac S H\right\rceil
                 \,\middle|\,W(x)=0,F\right)
             \le \exp[-(\epsilon/2-o(1))S].                              \qquad(6)
```
Take $u=k=\lceil(2+\epsilon)S/H\rceil$ in (5); the event is empty for $D<k$. The binomial choice costs at most $k\log(eCS/k)=O(S\log H/H)$. The Fourier term costs at least $\tfrac{k}{2}\log(m/k)\ge(1+\epsilon/2)S$ for large $H$, and $s\le S$. Thus at a slow ordinary mark a single independent full-width binary collision retains only a short common modular polynomial with a prescribed short-block witness. All conclusions condition on two actual binary endpoints agreeing. The open issue is a uniform positive lower bound for $S/m$ under only the high-order assumption.

## Local alternatives inside the same two words

There is a direct estimate requiring only the original multiplier. For an interval $I$ of $b$ sites let $N_I(U,V)$ count all replacements of the two words on $I$ which preserve both original endpoint values and the pointwise exclusive-or of the two masks. Outside $I$ retain the actual words. Include the unchanged pair. Write $K_b=|S_b(x)|$. Then
```math
   \Pr(N_I\le M\mid U(x)=V(x))
               \le M K_b\,e^s\,2^{-b}.                                  \qquad(7)
```
To prove it, fix both words off $I$ and the exclusive-or pattern on $I$. The $b$ first-word bits inside remain independent fair bits and determine the second-word bits there. Group the $2^b$ choices by their pair of endpoint values. For groups satisfying the global equality, the first endpoint on $I$ determines the second because their difference is fixed by the exterior. There are therefore at most $K_b$ such groups. The ones of size at most $M$ account for at most $M K_b$ choices. Averaging this unconditioned joint-event bound and dividing by $\rho$ proves (7). In particular, if a fraction $q>0$ of the actual returning pairs has at most $M$ replacements on the specified block, then
```math
      \log|S_m(x)|\ge \tfrac12\big(b\log2-\log M+\log q\big).
```
At $b$ proportional to $m$, even a subexponential lower bound for $q$ gives exponential growth if $\log M/b$ stays strictly below $\log2$.

These alternatives also supply short polynomial tests of the *same* full collision. Suppose $S=\log|S_m(x)|=o(m)$ and $\log m=o(S)$. Fix $b=\lceil 16S\rceil$ and $\epsilon>0$. With conditional probability at least $1-\exp[-c_\epsilon S]$, simultaneously on every interval of $b$ sites,

* at least $\exp(b\log2-3S)$ alternatives preserve both individual endpoints and the exclusive-or pattern;
* all but a fraction $\exp(-c_\epsilon S)$ of the nonidentity alternatives give first-word changes $F$ with $\deg\gcd(F,W)\le(2+\epsilon)S/\log(m/S)$ away from zero.

For the first assertion use (7) and the union bound over at most $m$ intervals. For the second, on one interval with available nonidentity alternatives, choose one uniformly using only the two *interior* words and auxiliary randomness. This uses no exterior data, because retaining both endpoints means retaining both interval sums. The first-word change $F$ is nonzero because the exclusive-or is fixed. Shift away its initial monomial. Conditional on the exposed interval before imposing the full return, the remaining difference digits still come from independent fair words. Divisibility of $W$ by any $k$-root submultiset of $F$ asks that this exterior difference attain a prescribed residue. There are at least $t'=\lfloor(m-b)/k\rfloor-1$ disjoint consecutive $k$-site blocks outside $I$. The modulus of the characteristic function of a fair difference is its nonnegative squared cosine factor, so (2) bounds any such prescribed atom by $[4^{-t'}\binom{2t'}{t'}]^k$, whenever $t'\ge1$. Taking the union over at most $\binom bk$ choices and conditioning on the full return costs at most $e^s$. With $k=\lceil(2+\epsilon)S/\log(m/S)\rceil$ this is $\exp[-(\epsilon/2-o(1))S]$, by the calculation for (6), since $b=o(m)$. This bounds the conditional expected fraction of offending alternatives, counted as zero when none exist. Markov's inequality and a union over all intervals prove the assertion after reducing $c_\epsilon$.

One may also require that both words change by the *same* signed polynomial, using only sites on which their original bits agree. On the agreement set $J\subset I$, the common bits are fair before conditioning. If $N_I^+$ counts the alternatives there including the identity, then $\mathbb E[1/N_I^+\mid J]\le K_b 2^{-|J|}$, by summing once per occupied endpoint. Each site enters $J$ independently with probability $1/2$. Thus $\Pr(N_I^+\le M\mid W(x)=0)\le M K_b e^s(3/4)^b$. At $b=\lceil16S\rceil$ there are at least $e^S$ such choices on every interval except with exponentially small conditional probability. The same exterior proof shows that all but an exponentially small fraction of these common signed changes satisfy the stated gcd bound. In either version both polynomials vanish at $x$; the degree bound controls all additional common roots and their multiplicities.

The same-sign choices also give an expectation bound with no conditioning loss. At any given site $i$, forcing $U_i=V_i$ costs $1/2$ before conditioning and leaves a collision probability at least $\rho$ on the other sites. Indeed adding an independent fair bit cannot increase the squared $\ell^2$ norm of the endpoint probabilities. Thus $\mathbb E[|J|\mid W(x)=0]\ge b/2$. Given the agreement pattern and all bits except the common bits on $J$, global agreement does not use these common bits. Whenever the conditioning holds they are still fair. The expected log size of their endpoint fiber equals $|J|\log2$ minus the entropy of their endpoint, which is at most $\log K_b$. Consequently
```math
    \log K_b\ge \tfrac12 b\log2
                      -\mathbb E[\log N_I^+\mid W(x)=0].                 \qquad(8)
```
This bounds the ordinary *block* support even when the collision is tested on a much longer word.
