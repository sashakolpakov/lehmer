# The whole codimension of a small binary word

Take the first $n$ powers of $x$ starting with $1$. As in the [interior layer construction](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#statement), allow either a nontorsion algebraic unit or a nonzero residue of order at least $n$ at an odd prime $p$ with $n\le\lceil\log_2p\rceil$. Write $S_b$ for the natural log of the number of sums using digits from zero through $b-1$. Put

~~~math
 S=S_2,\quad R=n/S,\quad L=\ln R,\quad J=\ln(3n),\quad
 g=H_n^*=\min_{\substack{\alpha\ \mathrm{nontorsion\ unit}\\\deg\alpha\le n}}
                  \ln M(\alpha) .
~~~

For the integer relation lattice $\Lambda_w$ at any width $w\le n$ put

~~~math
 B_t(w)=\min_{M\subseteq\Lambda_w}
          ((w-\mathrm{rank}\,M)t+\ln\det M),\qquad u=\ln\sqrt2 .
~~~

Here the determinant denotes covolume in the span, including $\det 0=1$. Write $M_t(w)$ for the minimizer of greatest rank and $k_t(w)$ for its codimension in $\mathbb R^w$.

## Bound at every threshold

**Theorem.** Suppose $R$ is sufficiently large and

~~~math
                  \min(R^2gL,R^{2/3}L)\ge C J                                          \tag{1}
~~~

for a sufficiently large absolute $C$. It suffices that $R\ge C' J^2/(\ln J)^2$ by the [log measure bound (7)–(8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs). For every $t\ge1000/R$,

~~~math
        \boxed{\displaystyle k_t(n)\ll \frac{S}{R^{1/3}L}.}             \tag{2}
~~~

For $v\ge t$ we have $0\le B_v(n)-B_t(n)\le(v-t)k_t(n)$. Moreover for every $b\ge2$,

~~~math
         \boxed{\displaystyle S_b\le B_t(n)
                    +O\left(\frac{S}{R^{1/3}}\left(1+\frac{\ln b}{L}\right)\right).}    \tag{3}
~~~

The [degree bound for a relation](sorting-the-prime-strides-before-counting-their-common-targets.md) applies over a wider range. Here we need the dimension of the actual minimizing space, including any contribution from roots of unity. The leading coefficient of the cost in (3) is one. The proof works at the given multiplier, including at abrupt decreases of a minimum taken over multipliers.

## Taking a plateau inside the word

It suffices to take $t=1000/R$ by [inclusion and the variational comparisons](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Write $B=B_t$ and $k=k_t$. Cost is nondecreasing in width and

~~~math
                   B(n)\le B_u(n)\le48S
~~~

by the [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). The minimizer at width $\lfloor n/4\rfloor$ is nonzero. It uses both endpoints, as otherwise an allowed unit shift contradicts inclusion of the shifted lattice in itself. Its translates make every coordinate active at every width from $n/2$ through $n$. At those widths the [active projection bound (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) gives $k(w)\ll S/L$. Each successive minimizing lattice contains both translates of the preceding one, so its rank increases by at least one.

Thus $k$ is nonincreasing in this range and has a plateau $k(w)=k(w+1)=D$ with $n/2\le w<n$. The [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives as the span all fitting multiples of a primitive positive-leading polynomial $F$ of degree $D$, with $F(0)\ne0$. Saturation holds in the ambient integer lattice. In the modular case the index in the saturation is at most $\exp(48S)<p$, hence prime to $p$, and in the native case use torsion freeness. Minimality then gives equality with the saturation. By Gauss's lemma the fitting shifts of $F$ are a basis. In particular $F(x)=0$.

For a monic polynomial $A$ of degree $d_A$ with unit constant term write $H_A=\ln M(A)$, $T_A(m)$ for the volume of its first $m$ shifts, and

~~~math
      E_A(m)=\ln T_A(m)-mH_A,\qquad D_w(A)=\ln T_A(w-d_A).
~~~

The excess $E_A$ is nonnegative, increasing weakly and concave, starting at zero. Indeed the residual lengths decrease weakly by shifting the previous trial, and Jensen and Parseval bound each length below by $M(A)$. The same lower bound includes the leading coefficient for a general integral polynomial. Thus $H_F\le B(w)/(w-D)\ll 1/R$, forcing unit end coefficients. We have

~~~math
       B(w)=tD+D_w(F),\qquad D+E_F(n)+nH_F\ll S .                     \tag{4}
~~~

Write $F=P C_0$ with $C_0$ its entire cyclotomic part. Then $P(x)=0$ also in the modular case. A cyclotomic factor vanishing at $x$ would have index equal to its order $r$, since indices divisible by $p$ cost at least $p-1$ in degree. Padding the shifts to length $r\ge n$ would contradict the [cycle lower bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), since their log covolume per rank is $O(1/R)$.

## Two prime ranges

Put $d=\deg P$, $h=\deg C_0$ and $U=R^{1/3}$. Write $P$ as a product of powers of distinct irreducibles $P_i$, with exponent gcd $m_i$ for each $P_i$ (the gcd of its positive exponents). Define $M_0=H_F/g$, so the number of factors even with multiplicities is at most $M_0$. By (1) and (4),

~~~math
          1\le M_0\ll 1/(Rg)\ll RL/(C J),\qquad
          L\ll\ln J .
~~~

The last bound follows from $g\ll 1/R$ and the log measure bound above. In particular $J\ll R$.

At the primes of size $c_0 R^{2/3}L$ in the [sorted stride estimate (6)](sorting-the-prime-strides-before-counting-their-common-targets.md#a-bound-on-factors-visible-at-many-primes), every nontorsion factor is visible at more than half the primes. Indeed $m_i\le n$ excludes at most $O(J/L)$ primes for any one factor, while the list has size $\asymp R^{2/3}$. The cutoff $10+\ln^+(1/g)\ll 1+\ln J$ there is admissible by (1). Use (4) at $w$ with $D+D_w(F)\ll S\ll w/R$ (rescaling $R$ by an absolute factor if needed). Thus

~~~math
                         d\ll S/(UL) .                                 \tag{5}
~~~

We next use **larger primes**, taking $V_0=\kappa RL$ and the more numerous of the lists in $[V_0,2V_0)$ and $[2V_0,4V_0)$. Fix $\kappa>0$ sufficiently small before choosing $C$. There are $\asymp\kappa R$ primes. Remove every prime dividing any $m_i$, at most $O(M_0 J/L)$ removals. This leaves a fixed proportion by choice of $C$.

Let $a$ be the product of the remaining primes. Group the $P_i$ by the minimal polynomial of the $`a`$th power of a root $z_i$. In one such group fix a conjugate $y$ of the common power. The fiber over $y$ among the distinct roots has size

~~~math
             \sum_{i\ \mathrm{in\ group}}
                  [\mathbb Q(z_i):\mathbb Q(z_i^a)]
               \le\sum_{i\ \mathrm{in\ group}} H_{P_i}/g
~~~

by the [stride factorization (4)](counting-all-the-degrees-in-a-common-binary-relation.md#losses-within-a-stride), since $(a,m_i)=1$ and no prime of the list divides another minus one. Label the fiber by residues modulo $a$ after choosing one $`a`$th root. For each prime $q$ giving a collision of two distinct roots under the $`q`$th power in this group, the chosen fiber contains such a pair by conjugacy. Draw one edge for this prime. Its endpoints differ in the $q$ coordinate alone under the Chinese remainder theorem. There is no cycle, as each edge uses its own coordinate. Thus removing all primes giving any collision costs at most $M_0$ further primes, by summing the fiber sizes.

Write $\mathcal Q$ for the final list, $l=|\mathcal Q|\asymp \kappa R$. For each $q$ let $P_q$ put the multiplicity of each root of $P$ at its $`q`$th power, using the prime subscript hereafter for this powered polynomial. These monic integral polynomials have degree $d$, log measure $qH_F$ and are pairwise coprime, also coprime to $P$. Indeed each power preserves its source field by injectivity on conjugates. If $z^q=v^r$ with $q\ne r$ among the primes or with $r=1$, then $v$ is a $`q`$th power in its own field by Bézout. This forces $H_v\ge qg$ by [the power bound (3)](counting-all-the-degrees-in-a-common-binary-relation.md#an-estimate-before-taking-determinants), whereas $H_v\le H_F=M_0g<qg$. Here $H_v$ is the log measure of the minimal polynomial of $v$.

## First separating the two parts

We claim

~~~math
               E_P(n)+E_{C_0}(n)+\max_{q\in\mathcal Q} E_{P_q}(n)
                           \ll S .                                     \tag{6}
~~~

For a fixed $q$ let $G_i$ put at each nonzero target the $`i`$th largest multiplicity in $F$ over its $q$ preimages. The second through penultimate layers all equal a cyclotomic product $`C'_q`$. Indeed at a primitive root of order $j$ at least $q-1$ preimages have order $qj$, and at nontorsion targets at most one preimage occurs. By [interleaving (8)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#all-the-layers-of-a-powered-polynomial) applied using (4),

~~~math
       \sum_{i=1}^q(\deg G_i+E_{G_i}(n))\ll S,\qquad
       H_{G_i}\le qH_F=O(\kappa L).
~~~

Here $\ln q=O(\ln(n/D))$ and $DqH_F\ll S$. The [interior layer identity](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md) reads

~~~math
         \frac{F(T) C'_q(T)^2}{G_1(T)G_q(T)C'_q(T^q)}
                                 =\frac{P(T)}{P_q(T)} .
~~~

For an order $j$ prime to $q$ the preimage multiplicities consist of one copy of the multiplicity at $j$ and $q-1$ copies of that at $qj$. For $q\mid j$ all are the latter. In each case the torsion multiplicities cancel. Also $`\deg C'_q+E_{C'_q}(n)\ll S/q`$ and $`E_{C'_q(T^q)}(n)\le qE_{C'_q}(n)`$ by separating shifts modulo $q$. Each polynomial in the displayed identity has degree $O(D)$, including $`q\deg C'_q\le qD/(q-1)`$. Thus the degree times log measure errors are $O(S)$ uniformly in $\kappa\le1$. The [signed quotient bound (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) now proves (6) for the reduced numerator and denominator, then for $F/P$.

## Absorbing the cyclotomic excess

Put $Y=E_{C_0}(n)$. Assume $h>0$, since otherwise (5) suffices for (2). The disjoint block bound gives $Y\gg hL$. We adapt the [density estimates (6)–(10)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides) to a longer prime range. We give the dependence on the new scale because the off-diagonal terms can now dominate the diagonal.

Use the notation there for the folded measures $\mu_A$, the pairing $\mathcal B$ with kernel $V(x)=-\ln|2\sin\pi x|$ and its nonnegative energy $\mathcal E$. For a shift count $n/4\le v\le n$, let $\nu$ be the bounded-density optimizer for $P$. Thus $\int\nu=d$, $0\le\nu\le v+d$ and $`V*\nu\le V*\mu_P+\delta_P`$ with $\delta_P\ll S/n$. Write $\rho_q$ for its pushforward by multiplication by $q$. As in the cited proof,

~~~math
    V*\rho_q\le V*\mu_{P_q}+q\delta_P,\qquad
    \mathcal E(\rho_q)\ll E_{P_q}(n)+d+dq\delta_P\ll S .
~~~

For different primes the pointwise comparisons and the folded resultant inequality give $\mathcal B(\rho_q,\rho_r)\le d(q+r)(H_F+\delta_P)\ll dL$. Hence

~~~math
        \mathcal E\left(l^{-1}\sum_q\rho_q\right)
            \ll S/l+dL\ll S/U .                                      \tag{7}
~~~

For clarity, $C_0(T)$ divides $`C_0(T^q)C'_q(T^q)`$ by the order calculation. The quotient is cyclotomic of degree $O(qh)$ since $`\deg C'_q\le h/(q-1)`$. Its pairing with $\nu$ is at most $O(qh(H_F+\delta_P))=O(\kappa hL)$ by the same pointwise and resultant bounds. Therefore

~~~math
      \mathcal B(\nu,\mu_{C_0})
       \ge \mathcal B(\rho_q,\mu_{C_0})
               +\mathcal B(\rho_q,\mu_{C'_q})-O(\kappa hL).
~~~

Replace both root measures on the right by their bounded-density optimizers at $n$. This costs $O(dY/n)$ in a lower bound, since $`E_{C'_q}(n)\ll Y/q`$ by interleaving on $C_0$. The two optimizers have energies $O(Y)$ and $O(Y/q)$ respectively. Average over $q$, using (7) in the first term and individual Cauchy–Schwarz in the second. This gives

~~~math
        \mathcal B(\nu,\mu_{C_0})\ge
              -O\left(\sqrt{SY/U}+\kappa hL+dY/n\right).                   \tag{8}
~~~

The constant on $\kappa hL$ is independent of $\kappa$. Take $m=w-d-h$, $b_0=\lfloor m/(UL)\rfloor$, $v=m-b_0$. We have $v\ge n/4$ eventually and $E_{C_0}(b_0)\gg Y$ by the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $\ln(b_0/h)\gg\ln(n/h)$ and $h=o(Y)$. Test the bounded-density variational formula for $F$ at $m$ with the sum of $\nu$ and the optimizer for $C_0$ at $b_0$. As in [the determinant comparison (10)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#comparing-the-two-determinants-at-the-same-width), their masses and caps add, giving

~~~math
     E_F(m)+\tfrac12(d+h)
        \ge E_P(v)+E_{C_0}(b_0)+\mathcal B(\nu,\mu_{C_0})-h\delta_P .
~~~

Concavity gives $E_P(w-d)-E_P(v)\ll(h+b_0)S/n$. Also the linear volume terms differ by $hH_F$. In (8) absorb the square root using a small multiple of $Y$ and an error $O(S/U)$. Choose $\kappa$ so small that the multiple of $\kappa hL$ also absorbs into the lower bound for $E_{C_0}(b_0)$. Since $h+dY/n=o(Y)$, (5) gives some absolute $c>0$ with

~~~math
             D_w(F)\ge D_w(P)+cY-O(S/U).
~~~

But the fitting shifts of $P$ are a trial at this very width, so $D_w(F)+t(d+h)\le D_w(P)+td$. Thus $Y\ll S/U$ and $h\ll S/(UL)$. Since $k(n)\le d+h$, this proves (2).

Finally the [projected cube estimate (5)](../2026-12-18/the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives $S_b\le B_t(n)+k_t(n)\ln b+\tfrac12\ln\binom n{k_t(n)}$. Indeed adding a fundamental cell to the digit points places the translates inside $b$ times the projected unit cube, up to translation. The log binomial term is $O(S/U)$ by (2), proving (3).
