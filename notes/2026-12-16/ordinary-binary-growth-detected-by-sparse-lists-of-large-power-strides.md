# Ordinary binary growth detected by sparse lists of large power strides

Let $p$ be prime and $n=\lceil\log_2 p\rceil$. Write $Y_n(z)$ for the number of ordinary subset sums of $1,z,\ldots,z^{n-1}$ in $\mathbb F_p$, and $K_n(z)$ for the reciprocal probability that two independent fair words have equal sums. Cauchy–Schwarz gives $K_n(z)\le Y_n(z)$. All unmarked logarithms are natural.

On each dyad $X<p<2X$, $X=2^{n-1}$, prescribe a list $\mathcal J_X$ of positive integers. Fix $0\le\kappa<1$ and assume
~~~math
                     \sum_{j\in\mathcal J_X}j\le X^{\kappa+o(1)}.              \tag{1}
~~~
On a set of primes of relative natural density one depending on the prescribed lists, take any sequence of marks $x$ with order at least $n$ and $g=(\log Y_n(x))/n\to0$. Each such mark has a positive integer $d\le(1+o(1))ng/\log(1/g)$ for which, simultaneously,
~~~math
             K_n(x^j)\ge p^{1-\kappa-o(1)}
              \qquad(j\in\mathcal J_X,\ j\ge4d).                               \tag{2}
~~~
One may choose which stride to test after seeing $p,x$ and all the secondary counts. In particular, fix $a>0$ and $0<\epsilon<1-\kappa$. If **one** $j\in\mathcal J_X$ with $j\ge an$ satisfies $K_n(x^j)\le p^{1-\kappa-\epsilon}$, the original mark has $Y_n(x)\ge p^\delta$ for some $\delta>0$ at all sufficiently large retained primes.

Testing all strides up to $X^u$ costs $\kappa=2u$ in (1). Testing a single stride of size $X^u$, or all powers of a fixed integer $\ell\ge2$ up to $X^u$, costs $\kappa=u$. For example one prescribed stride near $p^{3/4}$ still gives exponent $1/4-o(1)$ in (2). The earlier growing-stride theorem obtains $1-o(1)$ simultaneously up to any prescribed subpower cap and applies to both powers and roots. [Growing-stride theorem](../2026-12-15/a-degree-bound-for-two-binary-words-related-by-a-growing-power.md)

## Averaging the collision probability at every mark

The measured inverse at the original prime supplies a monic irreducible polynomial $P$ of a nontorsion unit $\alpha$, satisfying $P(x)=0\bmod p$. Its degree $d$ has the bound above, and $H=\log M(P)\le g+O(e^{-c/g})$. For sufficiently small fixed $s>0$ every mark with $g\le s$ has such a label in a common list of at most $X^{a(s)+o_s(1)}$ polynomials per dyad, where $a(s)\to0$ as $s\downarrow0$. The list may be restricted to $d\le n$, $H\le1$. These statements use the same measured label, and the size estimate counts all candidates meeting the bounds. [Measured inverse and catalogue, (1) and (3)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

At a conjugate with maximum modulus, $|\alpha|\ge2^{1/(4d)}$ by Dimitrov's theorem applied to the reverse polynomial. If $j\ge4d$, the corresponding conjugate of $\alpha^j$ has modulus at least two. At such a point the leading nonzero term of a signed binary word exceeds the sum of the absolute values of all earlier terms. Hence all $2^n$ native words at $\alpha^j$ are distinct. [Dimitrov, The Schinzel–Zassenhaus conjecture](https://annals.math.princeton.edu/articles/22975)

Take the difference $F(T)$ of two independent fair binary words of length $n$, keeping its actual probability law. The zero polynomial occurs with probability $2^{-n}$. For any other draw and any tested $j\ge4d$, the nonzero integer norm satisfies
~~~math
       \log|N_{\mathbb Q(\alpha)/\mathbb Q}F(\alpha^j)|
                         \le d\log n+j(n-1)H.                               \tag{3}
~~~
At a prime where $P$ has $u$ distinct scalar roots $x$ killing $F(x^j)$, the norm in (3) is divisible by $p^u$. In fact multiplication by $F(T^j)$ on $\mathbb Z[T]/(P)$ has cokernel surjecting onto the product of the $u$ residue fields, by evaluation and the Chinese remainder theorem modulo $p$. Thus summing first over dyadic primes and roots, then taking the expectation over nonzero draws **with their original probabilities**, gives
~~~math
 \sum_{X<p<2X}\ \sum_{P(x)=0\bmod p}
          \big(K_n(x^j)^{-1}-2^{-n}\big)
                   \le\frac{d\log n+j(n-1)H}{\log X}.
~~~
This includes all collisions of distinct binary words at every scalar root. For a fixed $s$, the sum over its labels and their allowed $j$ is at most $X^{\kappa+a(s)+o_s(1)}$, by (1).

For each fixed $0<\eta<1-\kappa$, choose $s=s(\eta)$ small enough that $a(s)<\eta/4$. The number of primes on which even one of the individual excesses in the sum exceeds $X^{-1+\kappa+\eta}$ is $O(X^{1-\eta/2})$ for large $X$. Outside these primes the lower bound for $K_n$ is $1/(2^{-n}+X^{-1+\kappa+\eta})$. To make a single set, take $\eta_i\downarrow0$ and the corresponding fixed cutoffs $s_i$. Choose increasing dyadic thresholds $X_i$ such that for every $X\ge X_i$ the union of the first $i$ exceptional sets in that dyad contains at most $X/(i\log X)$ primes. At $X_i\le X<X_{i+1}$ remove this union. Dyadic summation shows the removed primes have relative natural density zero. Along any sequence with $g\to0$, each fixed test $i$ applies eventually, proving (2). For the contrapositive choose $i$ with $\eta_i<\epsilon/2$, and reduce $s_i$ if necessary so that $4d\le an$ at $g\le s_i$. The original log support then exceeds $s_i n$ whenever the tested deficiency occurs.

The loss can also be expressed in terms of the **actual list sum** $T_X=\max(1,\sum_{j\in\mathcal J_X}j)$ and the measured original rate. On a further density-one set, uniformly at the tested strides as $g\to0$,
~~~math
       \log\frac p{K_n(x^j)}
          \le \log T_X+\left(\frac18+o(1)\right)
                         \frac{ng^2}{\log(1/g)}.                             \tag{6}
~~~
Indeed the same catalogue has at most $\exp((1/8+o(1))ns^2/\log(1/s))$ labels at cutoff $s$, uniformly in $n$ as $s\to0$. The inverse and the degree-height inequality also give $g\gg1/\log^3(2n)$. Bin rates between this bound and a sufficiently small fixed cutoff with successive endpoints of ratio $1+1/\log n$. In a bin with upper endpoint $s$ the total excess is at most the catalogue size times $T_X n^{O(1)}$. For fixed $\xi>0$, remove primes where any individual excess exceeds
~~~math
        \frac{T_X}{X}\exp\!\left((1/8+\xi)ns^2/\log(1/s)\right).
~~~
For a sufficiently small fixed cutoff the catalogue error is below $\xi/2$. Markov's inequality then saves $\exp[-(\xi/2)ns^2/\log(1/s)]$ beyond the factor $Xn^{O(1)}$. This removes $o(X/\log X)$ primes even after summing all bins, since the exponent dominates every fixed multiple of $\log n$. Add back the diagonal collision probability $2^{-n}$ and use $s/g=1+o(1)$ and $X<p<2X$. A diagonalization over $\xi\downarrow0$ and the fixed cutoffs as above proves (6). For example, at $j\ge an$, a measured deficiency $\log(p/(T_X K_n(x^j)))\ge\epsilon\log p$ gives
~~~math
 \log_p Y_n(x)\ge
   \left(\frac{2}{\sqrt{\log2}}-o(1)\right)
                      \sqrt{\epsilon\log(1/\epsilon)}
~~~
in the successive limits of large retained primes and small $\epsilon>0$, with $a>0$ fixed. To invert (6), test $g=2(1-\eta)\sqrt{(\log 2)\epsilon\log(1/\epsilon)}$ for fixed $\eta>0$ and use monotonicity of $g^2/\log(1/g)$ near zero. At a hypothetical violation $g\to0$ and eventually $4d\le an$. [Catalogue size and degree-height lower bound](two-free-bits-in-every-word-at-a-slow-prime-multiplier.md#four-algebraic-endpoints)

## Order and additive rank at a tested stride

Put $y=x^j$, $s=\operatorname{ord}_p(y)$, and let $u_i$ count original positions in residue class $i\bmod s$, for $0\le i<s$. If the two sampled words have equal counts within each class, their sums agree. Independence of these classes gives the exact upper bound
~~~math
 K_n(y)\le\prod_{i=0}^{s-1}\frac{4^{u_i}}{\binom{2u_i}{u_i}}.
                                                                            \tag{4}
~~~
Thus one can test the right side of (4) in place of $K_n(y)$ in the contrapositive. If $s=o(n)$, its logarithm is $O(s\log(1+n/s))=o(n)$.

There is also an additive test. Take a maximal dissociated subset of size $D$ of the powers of $y$ through exponent $n-1$. Dissociation means that these elements have no nonzero relation with coefficients in $\{-1,0,1\}$. By maximality every power has a representation by those $D$ elements with coefficients in $\{-1,0,1\}$. Fix one representation per position. Each of the $D$ integer coordinates of a fair word then has variance at most $n/4$. An integer variable of variance $V$ has Shannon entropy at most $\tfrac12\log(2\pi e(V+1/12))$, by adding an independent uniform variable on $[-1/2,1/2]$ and applying the Gaussian maximum entropy bound. Collision entropy is at most Shannon entropy, which in turn is bounded by the sum of these coordinate entropies. Consequently (2) forces
~~~math
                  D\ge (2(1-\kappa)-o(1))\frac{\log p}{\log n}
~~~
at **every** allowed stride of a slow original word. This holds for every maximal dissociated subset there.

## Reciprocal unit seeds with original order above the square root

Fix the degree-ten Salem unit $\tau=1.17628\ldots$ with minimal polynomial $P$, field $L=\mathbb Q(\tau)$, degree $d_0=10$, and $H=\log M(P)=\log\tau<0.17$. Take $\ell=31$. The polynomial is
~~~math
 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
~~~
Its discriminant $(-1)^{45}\operatorname{Res}(P,P')=1{,}332{,}031{,}009$ is $7\bmod31$, so $31$ is unramified in its splitting field. Modulo two it factors as
~~~math
       (T^5+T^3+T^2+T+1)(T^5+T^4+T^3+T^2+1).
~~~
Both factors divide $T^{32}-T$ and neither has a root in $\mathbb F_2$, so they are distinct irreducible quintics. In particular $2$ divides neither the discriminant nor the index of $\mathbb Z[\tau]$ in $\mathcal O_L$. At either prime above two, $\tau$ reduces to a nonidentity element of $\mathbb F_{32}^\times$, of order $31$. Every $31$st power in that residual group is one, so $\tau$ cannot be a $31$st power in $L$ (any such root would be an integral unit). For fixed $0<\kappa<1$, use the **single** stride $j=\ell^{\lfloor\kappa\log_\ell X\rfloor}$ on each dyad. A positive lower proportion of its primes have some original multiplier $x$ satisfying
~~~math
 \operatorname{ord}_p(x)>\tfrac{21}{20}\sqrt p,\qquad \operatorname{ord}_p(x)\mid(p-1)/4,\qquad
 P(x^j)=0\bmod p,\qquad
 Y_n(x^j)\le p^{\log_2\tau+o(1)},\qquad
 K_n(x)\ge p^{1-\kappa-o(1)}.                                                \tag{5}
~~~
In particular the sparse-stride contrapositive applies for $\kappa<1-\log_2\tau$. The explicit original exponent in (5) holds for all $\kappa<1$ by the following direct calculation.

For these $j$, the polynomial $P(T^j)$ is irreducible over $\mathbb Q$. If $\gamma^j=\tau$ and $e=[L(\gamma):L]<j$, then $w=N_{L(\gamma)/L}\gamma$ has $w^j=\tau^e$. Write $e=\ell^v e'$ with $\ell\nmid e'$ and $\ell^v<j$. The real field $L\subset\mathbb R$ has no nontrivial roots of unity of odd order, so $w^{j/\ell^v}=\tau^{e'}$. This makes $\tau$ an $\ell$th power in $L$ by Bézout, a contradiction. Also $L\subset\mathbb Q(\gamma)$, so the minimal degree is $d_0j$. For large $X$ this exceeds $n$. Every nonzero difference $F$ of the two words has nonzero resultant with $P(T^j)$, whose log absolute value is at most $d_0j\log n+(n-1)H$, since $M(P(T^j))=M(P)$. The same collision-weight summation now costs $X^{\kappa+o(1)}$ for this fixed seed. Outside a set of primes of relative density zero it proves the last bound in (5) for **every** scalar root $x$ of $P(T^j)$, by the previous diagonalization without a label list. Reduction cannot split any equal native word values at $\tau$. Their count is $O_P(n^{d_0}\tau^n)$ by the conjugate-box bound, giving the secondary upper bound.

### Fourth powers in the square-root order interval

Put $E=L(i,\tau^{1/4})$, $e_4=[E:L]\le8$ and $L_{31}=L(\zeta_{31})$. The field $E$ is the splitting field of $Z^4-\tau$ over $L$ and is unramified above $31$: its defining polynomial has discriminant a unit there, since $\tau$ is a unit and $31\nmid4$. In contrast $L_{31}/L$ is totally ramified of degree $30$ at every place above $31$, because $\Phi_{31}(Z+1)$ is Eisenstein there and $L/\mathbb Q$ is unramified at $31$. Every nontrivial intermediate field of this latter extension therefore ramifies there. It follows that $E\cap L_{31}=L$ and $[EL_{31}:L]=30e_4$.

Among degree-one prime ideals of $L$ of norm $X<p<2X$, retain those splitting completely in $E$ with $p\not\equiv1\bmod31$. Their total log norm is
~~~math
               \left(\frac1{e_4}-\frac1{30e_4}\right)X+o(X)
                           =\frac{29}{30e_4}X+o(X).                         \tag{7}
~~~
Indeed, for a fixed Galois extension $D/L$, the fixed-field prime ideal theorem applied to $D$ gives log weight $X/[D:L]+o(X)$ for the degree-one ideals of $L$ splitting completely there. Prime ideals of residue degree greater than one over $\mathbb Q$ contribute $o(X)$ over the dyad, and finite ramification contributes $O(1)$. A degree-one ideal of $L$ splits completely in $L_{31}$ exactly when $p\equiv1\bmod31$, apart from ramification. Subtract the split weights for $E$ and $EL_{31}$. Every retained reduction $y$ of $\tau$ is a fourth power and its prime satisfies $p\equiv1\bmod4$, because $i$ and a fourth root of $\tau$ reduce into the residue field.

To discard small orders, charge a root of exact order $r$ only to $N_{L/\mathbb Q}\Phi_r(\tau)$. This is a nonzero integer. Since $r\mid p-1$, the distinct primitive order-$r$ marks are roots of $\Phi_r$ modulo $p$. Each contributes one factor of $p$ by the evaluation argument in (3). Away from the fixed index divisors, different degree-one ideals over $p$ give different scalar roots of $P$.

Uniformly for complex $z$ and $r\ge1$, with $\omega(r)$ the number of distinct prime factors,
~~~math
      \log|\Phi_r(z)|\le\varphi(r)\log^+|z|
                          +O\!\left(2^{\omega(r)}\log(2r)\right).
~~~
For $|z|\ge1+1/r$ apply the Möbius product to $\Phi_r(z)/z^{\varphi(r)}$. All $2^{\omega(r)}$ contributing factors $1-z^{-u}$ have absolute value between $1/(r+1)$ and two. The maximum modulus principle on $|z|=1+1/r$ bounds the interior and $\varphi(r)\log(1+1/r)\le1$. Apply the bound to the $d_0$ conjugates of $\tau$. Summing through $R=\lfloor c\sqrt{2X}\rfloor$ and using $\sum_{r\le R}\varphi(r)=3R^2/\pi^2+O(R\log(2R))$ and $\sum_{r\le R}2^{\omega(r)}\le\sum_{r\le R}\sum_{u\mid r}1=O(R\log(2R))$, the log weight of all degree-one ideals with order at most $c\sqrt p$ is bounded by
~~~math
      \sum_{r\le R}\log|N_{L/\mathbb Q}\Phi_r(\tau)|
                \le \frac{6}{\pi^2}c^2HX+O_{P,c}(\sqrt X\log^2 X).           \tag{8}
~~~
Thus the lower proportion in the dyad is positive whenever
~~~math
            \frac6{\pi^2}c^2\log\tau<\frac{29}{30e_4},
        \qquad\text{equivalently}\qquad
            c^2<\frac{29\pi^2}{180e_4\log\tau}.
~~~
In particular $(6/\pi^2)(21/20)^2(17/100)<29/240$ and $H<17/100$. Subtract (8) from (7). Since there are at most $d_0$ degree-one ideals above each prime, a positive lower proportion of rational primes in every large dyad remain. Removing the exceptional primes for the collision estimate in (5) costs $o(X)$ log weight. At each surviving prime the $31$-power stride is an automorphism of $\mathbb F_p^\times$ preserving both orders and the fourth-power subgroup. The unique preimage $x$ of $y$ has $\operatorname{ord}_p(x)=\operatorname{ord}_p(y)>c\sqrt p$ dividing $(p-1)/4$. This proves (5) inside the reduced order interval. A uniform positive exponent for all generators in that interval remains open. [Order-interval reduction](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) · [Degree-ten benchmark](which-binary-digits-of-the-minimum-score-recover-the-modular-discriminant.md)

More generally, fix an integer $B\ge1$ coprime to $31$ and any nonnegative function $\varepsilon(p)\to0$. The two order conditions in (5) can be replaced by $\operatorname{ord}_p(x)>p^{1/2+\varepsilon(p)}$ and $\operatorname{ord}_p(x)\mid(p-1)/B$. Taking $\operatorname{lcm}(4,B)$ in place of $B$ retains the fourth-power condition as well. Take $E_B=L(\zeta_B,\tau^{1/B})$, the splitting field of $Z^B-\tau$ over $L$. It is unramified above $31$ because the polynomial discriminant is a unit there. The disjointness and splitting argument of (7) gives degree-one log weight $(29/(30[E_B:L]))X+o(X)$ on which $p\not\equiv1\bmod31$, $B\mid p-1$ and the marked root is a $B$th power. To retain almost all this weight, apply (8) with $R=\lfloor\sqrt{2X}/\log X\rfloor$ as the summation cutoff: roots of order at most $R$ cost $O_P(X/\log^2 X)=o(X)$. By the shifted-divisor theorem of Erdős and Murty, for any prescribed $\delta(p)\to0$ almost all primes have no divisor of $p-1$ between $p^{1/2-\delta(p)}$ and $p^{1/2+\delta(p)}$. Use $\delta(p)=\varepsilon(p)+3\log\log p/\log p$. In the dyad its lower endpoint is below $R$, and its upper endpoint is at least the required threshold. The removed rational primes carry $o(X)$ degree-one log weight. The power map again preserves the specified subgroup and the order, proving the claim for every fixed $B$ as above. [Järviniemi, discussion after Lemma 1.1 and reference 7](https://arxiv.org/pdf/2106.09813#page=1)

## A discriminant prefix within logarithmically many widths of saturation

On the dyad $X=2^{n-1}<p<2X$ take the single explicit exponent $j=31^{\lceil\log_{31} n\rceil}$. Fix a positive integer $D$ coprime to 31, and any nonnegative $\epsilon(p)\to0$. There is a constant $C_D$ such that on a positive proportion of primes in each sufficiently large dyad there is a multiplier $x$ whose order $r$ satisfies
~~~math
  p^{1/2+\epsilon(p)}<r,\qquad r\mid(p-1)/D,\qquad P(x^j)=0\bmod p.
~~~
At that same $x$, with $L=n-\lceil\log_2(n\ln n)\rceil-C_D$, one has
~~~math
   Y_m(x)>2^{m-1}\quad(1\le m\le L),\qquad
   Y_n(x)\gg_D \frac{p}{n\ln n},\qquad
   Y_n(x^j)\ll n^{10}\tau^n.                                           \tag{9}
~~~
Thus almost the entire original width has the same threshold crossings as the modular discriminant, although the powered multiplier has original-width exponent at most $\log_2\tau+o(1)$ in base $p$. More precisely put $k_m=\lceil\log_2Y_m(x)\rceil$, $k_0=0$, and $U_x(q)=q\prod_{m\ge1}(1-q^m)^{24(k_m-k_{m-1})}$. Then
~~~math
                U_x(q)\equiv\Delta(q)\pmod {q^{L+2}}
                     \qquad\text{in }\mathbb Z[[q]].                    \tag{10}
~~~
The assertion is about an exact prefix of the integral series at the actual finite-group multiplier. [Discriminant comparison from the threshold crossings](the-modular-discriminant-error-from-crossings-of-binary-support-sizes.md)

For the proof, $n\le j<31n$, and $P(T^j)$ is irreducible of degree $10j$ by the argument above. At width $L$ no nonzero difference of two binary words can annul a native root. Its norm has log magnitude at most $10j\ln L+LH\ll n\ln n$. As in (3), the sum over all primes of this dyad and all their scalar roots of $P(T^j)$ of the excess collision probability above $2^{-L}$ is $O(n\ln n/\ln X)$. The proportion of primes on which any of these excesses is at least $2^{-L}$ is consequently $O(n\ln n\,2^L/X)=O(2^{-C_D})$. Take $C_D$ large enough to retain a positive proportion of the degree-one primes from the preceding section. At each surviving root the collision probability is strictly below $2^{1-L}$, so $k_L=L$. Each increment is at most one. Therefore $k_m=m$ through $L$, and monotonicity of the support gives the second bound in (9). Every missing Euler factor has index at least $L+1$, which proves (10). The powered upper bound is the fixed native conjugate-box estimate already used in (5).

The partition coefficient $A(p,x)$ at weight $n^2$ from the [finite coefficient theorem](a-partition-coefficient-at-the-square-of-the-binary-width.md#the-coefficient-at-reductions-of-a-fixed-salem-number) also satisfies
~~~math
                     \ln A(p,x)=n\Phi(1)+O_D(\ln n),                    \tag{11}
~~~
where $\Phi$ is given by (5) of that note. To verify it, compare with exactly one crossing at each of the sizes $1,\ldots,n$. The actual product also has exactly $n$ crossings in all, since each new nonzero power strictly enlarges the support until the prime field is full. The two lists agree through $L$ and each has $O_D(\ln n)$ later sizes. At the fixed minimizing $t$ in $\Phi(1)$ their logarithmic partition functions at $e^{-t/n}$ differ by $O_D(\ln n)$, since $K(tm/n)$ is bounded for $m>L$. The model log partition function equals $24n\int_0^1 K(tu)\,du+O(\ln n)$ by the decreasing Riemann sum, including its integrable logarithmic singularity. The tilted mean differs from $n^2$ by $O_D(n\ln n)$ by the same comparison applied to the bounded function $u/(e^{tu}-1)$. The first $L$ sizes provide variance comparable to $n^3$, and the sum of third absolute centered moments is $O(n^4)$ over all $24n$ geometric variables. The interval estimate in the cited proof of (5) therefore gives (11). In particular $A(p,x)$ is within a polynomial factor of the 24-colored partition count at weight $n^2$ with every size from one to $n$ available.

In the same family there is a uniform estimate after **arbitrary deletions** from the original $n$ sites. For a mask $I\subseteq\{0,\ldots,n-1\}$, let $K(I)$ be reciprocal collision probability and $Y(I)$ its support. On a positive proportion of primes in every sufficiently large dyad the very same mark can be chosen so that, simultaneously for every mask,
~~~math
       Y(I)\ge K(I)\ge 2^{(1-O_D((\ln n)/n))|I|}.                       \tag{12}
~~~
For any fixed $0<\theta<1/2$ such that $H_2(\theta)+\theta<1$, all masks of size at most $\theta n$ are actually injective. Here $H_2(t)=-t\log_2 t-(1-t)\log_2(1-t)$. For instance $\theta=1/5$ works.

Indeed the number of nonzero signed differences supported on at most $\theta n$ sites is at most $2^{n(H_2(\theta)+\theta)}$. Each has nonzero norm at a root of $P(T^j)$ of log magnitude $O(n\ln n)$, since the degree exceeds $n$. The union of all prime divisors in the dyad of these norms has size $o(X/\ln X)$. This proves exact injectivity on all the small masks. At every retained prime, the width-$L$ collision estimate used in (9) gives $K_n(x)\ge K_L(x)>2^{L-1}$, because adding independent digits decreases collision probability by the convolution inequality. Conditioning the two full words to agree off $I$ gives $1/K_n(x)\ge 2^{|I|-n}/K(I)$. Hence $K(I)\gg_D 2^{|I|}/(n\ln n)$ at every mask. Combining this with exact injectivity through $n/5$ proves (12), with no error for the small masks.

At these orders there can be **linearly many such multipliers at once**. On a positive lower proportion of the primes of each large dyad there is one scalar benchmark root $z$ of order $r>p^{1/2+\epsilon(p)}$ with $r\mid(p-1)/D$ such that $\gg_D n$ distinct $x$ of order $r$ satisfy (9)–(12), each with its own $j\in[n,2n]$ and the same value $x^j=z$. The fixed exponent $31^{\lceil\log_{31} n\rceil}$ of (9) can be retained as an additional required reading on those primes. Enlarge $C_D$ when imposing these requirements together.

For the proof choose a homomorphism from the units of $\mathbb Q(\tau)$ to $\mathbb Z$ nonzero at $\tau$, and let $u$ be the absolute value there. As in the [same-order partition argument](a-partition-coefficient-at-the-square-of-the-binary-width.md#many-near-equalities-at-one-exact-order), $P(T^j)$ is irreducible for every $(j,u)=1$. On a positive lower proportion of the primes carrying a suitable $z$ there are $\ge b_D n$ integers $j$ in $[n,2n]$ coprime to $u(p-1)$ for a constant $b_D>0$. In the sieve there, periodicity counts the integers in this translated interval and each prime $\ell$ in the larger-prime tail removes at most $n/\ell+1$ choices. The added ones sum to $O(\ln p/\ln\ln p)=o(n)$ by the elementary bound for the number of distinct prime factors of $p-1$ (their product is at least their count factorial).

Sum the excess probability at width $L$ over the at most $n+1$ candidate exponents, counting individual prime and stride pairs with a bad root. The bound giving (9) says the dyadic prime mean of their number is $O(n2^{-C_D})$. By Markov, choosing $C_D$ large leaves a positive lower proportion of the selected primes with fewer than $b_D n/2$ bad exponents and no failure at the single additional stride. The union bound for (12)'s exact small-mask injectivity tolerates the additional factor $n+1$ as well. On every remaining suitable exponent take the unique $j$th root of $z$, which has order $r$. Distinct choices give different roots since $r>2n$. Equations (9)–(12) apply to each of them.
