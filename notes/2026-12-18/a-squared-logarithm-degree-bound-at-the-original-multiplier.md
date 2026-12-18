# A squared logarithm in the degree bound at the original multiplier

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_j(y)$ for the number of sums of subsets of $1,y,\ldots,y^{j-1}$ in the field containing $y$. Put $g=(\ln Y_n(x))/n$.

**Theorem at every prime.** Fix $\eta>0$. At every sufficiently large prime with

~~~math
                         g\le(\ln n)^{-1-\eta}
~~~

there is a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H=\ln M(\alpha)$ reducing to $x$. Two binary words of width $n$ agree at $x$ exactly when they agree at $\alpha$. Moreover, for a constant $c_\eta>0$,

~~~math
 \begin{aligned}
    \ln Y_n(x)&\ge nH+c_\eta d\big(\ln(1/g)\big)^2,
    \\ d&\ll_\eta \frac{ng}{(\ln(1/g))^2}.
 \end{aligned}                                                         \tag{1}
~~~

The first estimate retains the full term $nH$. In particular, any sequence with $g\to0$ in this range must have $g>H$. The estimate still allows $H$ to approach zero with $d$ much smaller than $ng/(\ln(1/g))^2$. It does not prove a uniform positive exponent.

For a unit in characteristic zero define the negative logarithm of the largest atom by

~~~math
 A_N(\alpha)=-\ln\max_y\Pr\left(\sum_{j=0}^{N-1}B_j\alpha^j=y\right),
~~~

where the $B_j$ are independent fair bits.

**Native theorem.** For every $\eta>0$ there are $R_\eta,c'_\eta>0$ such that every nontorsion algebraic unit $\alpha$ of degree $d$ satisfies

~~~math
   A_N(\alpha)\ge c'_\eta d(\ln R)^2,\qquad
   R=N/d\ge\max\{R_\eta,(\ln(2d))^{1+\eta}\}.                           \tag{2}
~~~

The [congruence ideal estimate](../2026-12-11/using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md) gives a degree term of order $d(\ln R)^{3/2}/\sqrt{\ln\ln R}$ for large $R$ without the additional condition on $d$. To obtain (2) we combine the polynomials of several powers $\alpha^{2^i}$ and test divisibility by their product. Taylor coefficients at lifts of roots modulo two impose congruences on the coefficients in each of many disjoint sets of positions. The positions in one set have the same 2-adic valuation.

## Field degrees along the powers of two

First suppose that $-\alpha$ is not a conjugate of $\alpha$. We prove (2) under this assumption allowing $R\ge \tfrac12(\ln(2d))^{1+\eta}$ and sufficiently large $R$. For every $i\ge1$,

~~~math
              e_i=[\mathbb Q(\alpha):\mathbb Q(\alpha^{2^i})]\le2.       \tag{3}
~~~

For $i\ge2$ take a finite Galois extension containing $\alpha$ and a primitive $`2^i`$th root $\zeta$ of unity. The subgroup fixing $\alpha^{2^i}$ acts on the roots $\alpha\zeta^j$ by $j\mapsto aj+b\bmod 2^i$, with $a$ odd. An element with $a\equiv1\bmod4$ must have $b=0\bmod 2^i$. Otherwise, with $u=i-1-v_2(b)$, its $`2^u`$th iterate sends $0$ to $2^{i-1}$. Indeed the geometric sum of length $2^u$ has valuation $u$ by factoring it into $1+a^{2^h}$ for $0\le h<u$. This would produce the forbidden conjugate $-\alpha$. The subgroup with $a\equiv1\bmod4$ has index at most two, so the orbit of $0$ has size at most two. For $i=1$ the degree bound is immediate.

For general $\alpha$ take the largest power of two $e$ such that its minimal polynomial has the form $P_0(T^e)$. Then $\beta=\alpha^e$ has irreducible polynomial $P_0$ of degree $d/e$, and $-\beta$ is not conjugate to $\beta$ by maximality. The $e$ residue classes of positions use independent coefficient directions $1,\alpha,\ldots,\alpha^{e-1}$ over $\mathbb Q(\beta)$. Their independent sums give

~~~math
             A_N(\alpha)\ge e A_{\lfloor N/e\rfloor}(\beta).
~~~

Here we shortened every class to the shortest length, which can only increase the largest atom. The new width divided by degree lies in $[R-1,R]$. This proves the reduction to the case just described.

## One Gaussian divisibility test using the original bits

Henceforth assume (3) and $R\ge\tfrac12(\ln(2d))^{1+\eta}$. Put

~~~math
       U=\log_2 R,\qquad \delta=\frac{\eta}{40(1+\eta)}.
~~~

We may assume $H\le U^2/R$. Indeed the [one-site collision bound (2)](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) bounds the collision probability at width $N$ by

~~~math
                   \left(\frac{1+\exp(-(e^{2H}-1)/2)}{2}\right)^N .
~~~

The largest atom is at most the square root of the collision probability. Thus $A_N(\alpha)\gg N\min(H,1)$, sufficient in the other range.

Take a power of two $t$ in $[\delta U/4,\delta U/2]$. Choose $t$ different integers $i$ in

~~~math
               (1-4\delta)U\le i\le(1-3\delta)U .
~~~

All choices below are for sufficiently large $U$ in terms of $\eta$. Let $P_i$ be the monic minimal polynomial of $\alpha^{2^i}$ and put $C=\prod_i P_i$ over the chosen indices. Distinct $P_i$ are coprime since the absolute logarithmic Weil heights of their roots are $2^i H/d$, all different. Set

~~~math
       w=\lfloor d\,2^{\delta U}\rfloor,\qquad
       r=\lfloor2^{2\delta U}\rfloor,\qquad
       s^2=(r+1/2)/2 .
~~~

For a monic integral $F$ write $\Lambda_F$ for the lattice of coefficient vectors of integer multiples of $F$ of degree below $w$, including zero. Define

~~~math
 \Theta_F(u)=\sum_{v\in\Lambda_F}e^{-\|v\|^2/(2u^2)},\qquad
 D_F(u)=w\ln(\sqrt{2\pi}u)-\ln\Theta_F(u).
~~~

For each selected index,

~~~math
                    A_N(\alpha)\ge D_{P_i}(s)-O(w/r).                   \tag{4}
~~~

Here are the details of the [test on the original sites](../2026-12-11/merging-the-dyadic-and-triadic-relations-of-one-ordinary-binary-word.md#testing-the-same-original-bits). Write $q=2^i$, so $2r\le q$ and $qw\le N$. By Fourier inversion on the character torus of $\mathbb Z[\alpha]$, every atom is at most the Haar integral of the product of the absolute cosines $|\cos(\pi\chi(\alpha^j))|$, using additive characters valued in $\mathbb R/\mathbb Z$. Keep the sites $j=b+qk$ with $0\le b<2r$ and $0\le k<w$, dropping the other factors. Hölder across $b$ raises each group's factors to power $2r$. For fixed $b$ this integral is the probability that the sum of independent signed binomial digits on $\alpha^{b+qk}$ vanishes. The common multiplier $\alpha^b$ cancels, so the integral is independent of $b$. The digit law is

~~~math
                 p_r(j)=4^{-r}\binom{2r}{r+j}\quad (|j|\le r)
~~~

and zero elsewhere. The resulting coefficient vector must belong to $\Lambda_{P_i}$. For $1\le j\le r$,

~~~math
 \ln\frac{p_r(j)}{p_r(j-1)}
    =\ln\frac{r-j+1}{r+j}\le-\frac{2j-1}{r+1/2}.
~~~

Thus $p_r(j)\le p_r(0)e^{-j^2/(2s^2)}$ by symmetry, and Stirling gives $\sqrt{2\pi}s p_r(0)=1+O(1/r)$. This proves (4).

For coprime monic $F,G$ a Gaussian comparison gives

~~~math
      \Theta_F(u)\Theta_G(u)
        \le\Theta_{FG}(u/\sqrt2)\left(\sum_{a\in\mathbb Z}
                                         e^{-a^2/(4u^2)}\right)^w .
~~~

Indeed, for fixed difference $h$ of the two vectors, the possible midpoints form a translate of $\Lambda_{FG}$ if the set is nonempty. Completing squares gives the factor $`e^{-\|h\|^2/(4u^2)}`$. A translated Gaussian lattice sum is at most its centered value by projection onto the span and Poisson summation. Sum over all $h\in\mathbb Z^w$. The one-dimensional factor is $2\sqrt\pi u(1+O(e^{-c u^2}))$ for $u\ge1$. Thus

~~~math
        D_F(u)+D_G(u)\ge D_{FG}(u/\sqrt2)-O(w e^{-c u^2}).
~~~

Apply this comparison in a balanced binary tree to the $t$ polynomials at scale $s$. With $\sigma=s/\sqrt t$ and an absolute $c>0$ we get

~~~math
       t A_N(\alpha)\ge D_C(\sigma)
                  -O(tw/r+tw e^{-c\sigma^2}).                          \tag{5}
~~~

Let $W(T)=\sum_{j<w} W_j T^j$ have independent integer coefficients of probabilities proportional to $e^{-a^2/(2\sigma^2)}$. By Poisson summation once more,

~~~math
          D_C(\sigma)=-\ln\Pr(C\mid W)-O(w e^{-c\sigma^2}).            \tag{6}
~~~

All the errors in (5) and (6) are $o(td)$ since $\sigma^2\asymp 2^{2\delta U}/t$.

## Taylor coefficients over residue roots

Work in a finite extension of $\mathbb Q_2$ containing all conjugates and the Teichmüller lifts needed below, and normalize the valuation by $v_2(2)=1$. Let $z$ run over the distinct roots in $\overline{\mathbb F}_2$ of the reduction of the minimal polynomial $P$ of $\alpha$. Denote their multiplicities by $m_z$, so $\sum_z m_z=d$. All are nonzero. Write $[z]$ for the unique root of unity of odd order lifting $z$.

For a conjugate $\gamma$ over $z$ we have $v_2(\gamma-[z])\ge1/m_z$. In fact in the expansion of $P([z]+T)$ the first coefficient that is a unit is the one of degree $m_z$. The earlier coefficients are divisible by two since $[z]$ lies in an unramified extension. If the positive valuation of $\gamma-[z]$ were smaller than $1/m_z$, the term of degree $m_z$ would have strictly least valuation, impossible at a root. For the effect of a power on this bound see also [the local multiplicity estimate](../2026-12-13/deep-frobenius-congruences-from-repeated-residue-roots.md#the-discriminant-at-a-chosen-multiplicity-scale).

On squaring a unit $1+y$ with $v_2(y)>0$ the new difference from $1$ has valuation at least $\min(2v_2(y),1+v_2(y))$. Apply this to $\gamma/[z]$. Frobenius permutes the residues, preserving their multiplicities, and $[z]^{2^i}=[z^{2^i}]$. Each root of $P_i$ occurs $e_i$ times among the $`2^i`$th powers of the conjugates of $\alpha$. Thus $P_i$ has $m_z/e_i$ roots over $z$, each at distance from $[z]$ of valuation at least $\min(1,2^i/m_z)$. After reaching valuation one, each further squaring adds at least one.

Call a residue good if $m_z\le B=2^{(1-5\delta)U}$. For each selected $i$, the depth over every good residue is at least $\delta U/2$, since valuation one is reached by $\lceil\log_2 m_z\rceil$ squarings. Moreover

~~~math
                           \sum_{m_z>B}m_z=o(d).                        \tag{7}
~~~

Indeed take any one selected $i$. The Vandermonde bound gives

~~~math
       \ln|\mathrm{disc}(P_i)|\le d\ln d+2d\,2^iH
                                    \ll d\ln(2d),
~~~

since $\ln M(P_i)\le2^iH$ and $2^iH\le U^2 2^{-3\delta U}$. Over a residue with $m_z>B$, (3) gives at least $m_z/2$ roots. Pairs there contribute $\gg m_z^2\min(1,2^i/m_z)\ge c m_z B$ to the valuation of this nonzero integer discriminant. Finally $\ln(2d)\le(2R)^{1/(1+\eta)}=o(B)$ by the choice of $\delta$. This proves (7) and is the step using the degree condition in (2).

For a polynomial $F$ write $F^{[j]}(y)$ for the coefficient of $T^j$ in $F(y+T)$. At each good $z$ put $L_z=t m_z$. At least $L_z/2$ roots of $C$ lie over $z$. If $C\mid W$ in $\mathbb Z[T]$, then

~~~math
 v_2\!\left(W^{[j]}([z])\right)
       \ge\frac{\delta U}{2}(L_z/2-j)
                        \qquad (0\le j\lt L_z/2).                          \tag{8}
~~~

In the expansion about $[z]$, at most $j$ of those linear factors can supply a term of degree one. All the remaining factors over $z$ supply constant terms of valuation at least $\delta U/2$, and the cofactor is integral.

## Reading disjoint sets of coefficients of one polynomial

Put

~~~math
      K_z=\lfloor L_z/100\rfloor,\qquad K=\sum_{z\ \mathrm{good}}K_z,
               \qquad \lambda=\lfloor\delta U/200\rfloor .
~~~

By (7), $K\asymp td$. We exhibit $\lambda$ disjoint sets of $K$ coefficients, each constrained to individual residue classes modulo $2^\lambda$ once the preceding sets and all unselected coefficients are fixed.

For $b\ge0$ set $M_b=2b+\lambda$ and define

~~~math
 B_b(X)=
  \left(\sum_{j=M_b}^{2M_b-1}\binom{2M_b-1}{j}
                         X^j(1-X)^{2M_b-1-j}\right)
                   \binom{(X-1)/2}{b}.
~~~

For an even integer $X$ the parenthesized sum is zero modulo $2^{M_b}$, and for an odd integer it is one modulo $2^{M_b}$ by the complementary terms of the binomial expansion. The last factor has coefficient denominators of valuation at most $b+v_2(b!)\le2b$. Consequently

~~~math
 B_b(X)\equiv
 \begin{cases}
         0 & X\text{ even},
         \\ \binom{(X-1)/2}{b} & X\text{ odd}
 \end{cases}
                    \pmod{2^\lambda}\qquad (X\in\mathbb Z).             \tag{9}
~~~

Let $`D=T\,d/dT`$. For every good $z$, $0\le b<K_z$ and $0\le a<\lambda$, divisibility by $C$ implies

~~~math
                  \big(B_b(D/2^a)W\big)([z])\equiv0
                                         \pmod{2^\lambda}.             \tag{10}
~~~

Here a congruence means valuation of the difference at least $\lambda$. Indeed $B_b$ has degree at most $J=5b+2\lambda$ and its coefficients have valuation at least $-2b$. Each $D^kW$ at $[z]$ is an integral linear combination over the valuation ring of the Taylor coefficients through order $k$, by iterating the product rule. As $t\ge\delta U/4$, we have $\lambda\le L_z/50$, so $J\le 9L_z/100$. By (8) the valuation in (10) is at least

~~~math
       \frac{\delta U}{2}(L_z/2-J)-2b-aJ
         \ge \frac{41}{200}\delta U L_z-\frac{L_z}{50}
                      -\frac{9}{100}\lambda L_z\ge\lambda
~~~

for sufficiently large $U$. This accounts for the divisions by $2^a$ even on monomials whose exponents are not multiples of $2^a$.

Select the positions

~~~math
              j=2^a(2h+1),\qquad 0\le a<\lambda,\quad 0\le h\lt K.
~~~

These are distinct and below $w$, since $2^\lambda K\le 2^\lambda td=o(w)$. Fix all other coefficients, then expose the selected sets in increasing order of $a$. In (10) the operator multiplies the coefficient at $j$ by $B_b(j/2^a)$. At stage $a$ the earlier sets are known in full. By (9) the later sets contribute zero modulo $2^\lambda$. The matrix on the current set has entries, modulo $2^\lambda$,

~~~math
            \binom hb [z]^{\,2^a(2h+1)}
                 \qquad (z\ \mathrm{good},\ 0\le b\lt K_z,\ 0\le h\lt K).
~~~

It is invertible over the valuation ring. Indeed the reduction is, up to nonzero row factors, the matrix taking a polynomial of degree below $K$ to its Taylor coefficients of orders $0,\ldots,K_z-1$ at the distinct points $z^{2^{a+1}}$. The kernel is zero by divisibility by the product of the corresponding powers of the linear factors. Thus if the equations are consistent, each current integer coefficient is forced into one class modulo $2^\lambda$. This remains true if some known terms have negative valuation, by subtracting any two solutions.

An integer Gaussian of width $\sigma\ge 2^\lambda$ assigns probability at most $O(2^{-\lambda})$ to any such class. This follows by bounding its unnormalized mass there by $1+O(\sigma/2^\lambda)$ and its normalizer below by $\sqrt{2\pi}\sigma$. Our $\sigma=s/\sqrt t$ satisfies this inequality eventually. The $K$ current coefficients are independent before imposing the current equations. The constraints at earlier stages are determined by the already exposed coefficients. Multiplying the conditional bounds therefore gives

~~~math
                \Pr(C\mid W)\le (C_1 2^{-\lambda})^{K\lambda}
                  \le \exp(-c K\lambda^2)
~~~

for absolute $C_1,c>0$ and large enough $U$. By (5) and (6),

~~~math
        A_N(\alpha)\gg K\lambda^2/t\gg_\eta d(\ln R)^2.
~~~

Together with the initial field reduction this proves (2).

## Returning to the original multiplier

The [measured inverse theorem (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) supplies a nontorsion unit $\alpha$ with its monic minimal polynomial vanishing at $x$, and

~~~math
         H\le g+O(e^{-c/g}),\qquad d\ll ng/\ln(1/g).
~~~

Every modular signed collision of weight at most $\exp(c'/g)$ at width $n$ vanishes at $\alpha$ for an absolute $c'>0$. In the stated regime $\exp(c'/g)>n$ eventually. Thus the entire binary partition lifts. The reverse implication follows by reduction, so $Y_n(x)=Y_n(\alpha)$.

Let $S_j$ be the Shannon entropy in nats of the fair binary sum at $\alpha$ of width $j$, with $S_0=0$. The increment $S_j-S_{j-1}$ is the mutual information between the first bit and that sum, since knowing the bit leaves a scaled independent sum of width $j-1$. Appending an independent term cannot increase this mutual information. Therefore each increment is at least $\lim_{j\to\infty} S_j/j$. The [native collision estimate (3)](../2026-12-15/the-degree-gain-in-ordinary-subset-counts-at-small-mahler-measure.md#bounding-collisions-uniformly-in-the-biases), applied to fair bits at fixed $\alpha$ and widths tending to infinity, gives

~~~math
                   S_j-S_{j-1}\ge H-CH e^{-c/H}
~~~

for absolute $c,C>0$ when $H$ is small, since Shannon entropy dominates collision entropy.

In fact put $V=\min(n/d,1/H)$ and $m=\lfloor dV\rfloor$. Then $V\gg1/g$, $m\le n$ and $mH\le d$. Since $g\le(\ln n)^{-1-\eta}$ and $d\le n$, we have $m/d\ge(\ln(2d))^{1+\eta/2}$ eventually. Apply (2) with parameter $\eta/2$ at this shorter width. Using $S_m\ge A_m(\alpha)$ and $nH e^{-c/H}=o(1)$ gives

~~~math
 \begin{aligned}
   \ln Y_n(x)&\ge S_n\ge A_m(\alpha)+(n-m)(H-CH e^{-c/H})
             \\ &\ge nH+c''_\eta d(\ln V)^2-d-o(1).
 \end{aligned}
~~~

As $V\to\infty$, this proves (1), even with $\ln V$ in place of $\ln(1/g)$ after choosing the constant appropriately.
