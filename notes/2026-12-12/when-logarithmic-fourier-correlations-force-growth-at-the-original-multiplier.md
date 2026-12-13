# When logarithmic Fourier correlations force growth at the original multiplier

At an odd prime $p$, write $n=\lfloor\log_2p\rfloor+1$. For a uniform nonzero frequency $h$ put

```math
 f(h)=\log|1+e^{2\pi i h/p}|,\qquad
 C_p(y)=\mathbb E_h f(h)f(yh),\qquad \sigma^2=\pi^2/12.
```

The mean of $f$ is exactly zero, by $f(h)=\log|1-e^{2\pi i 2h/p}|-\log|1-e^{2\pi i h/p}|$. For $x\ne0$ the array $(C_p(x^{i-j}))_{0\le i,j<n}$ is the covariance matrix $\Gamma$ of the individual logarithmic Fourier amplitudes of the ordinary binary word. At **every** sufficiently large prime, if the order of $x$ modulo signs is at least $n$, then for each fixed $\delta>0$,

```math
  \|\Gamma-\sigma^2 I\|_{\rm op}\ge\delta
     \quad\Longrightarrow\quad |S_n(x)|\ge e^{c_\delta n}.              \tag{1}
```

Thus every sequence of eligible multipliers with subexponential growth would have the *entire* covariance matrix tending to that of independent uniform phases, in operator norm. The criterion tests arbitrary real linear combinations of all $n$ logarithms. It also gives an all-prime way to transfer two observations at remote powers back to $x$. Fix $B,C>0$. Suppose $1\le d\le Bn$, $k\ge1$, the order of $x$ exceeds $2(k+1)d$, and

```math
      |C_p(x^{kd})|\ge e^{-Ck},\qquad
      |C_p(x^{(k+1)d})|\ge e^{-C(k+1)}.                                \tag{2}
```

Whenever $k\le c_C\sqrt{\log p}$ for a sufficiently small positive $c_C$, one has $|S_n(x)|\ge e^{c_{B,C}n}$. The final exponent is independent of $k$, including along $k\to\infty$ when each measured correlation can go to zero. An example below realizes that decay at actual primes. Supplied covariance tests are sufficient conditions for growth. Their failure at a multiplier does not bound its growth from above.

## Resolving a covariance into one rational number

Take $2\le Y$, $2Y^2<p$, with integer truncation understood. If there are coprime positive integers $u,v\le Y$ with $y\equiv\pm u/v\pmod p$, they are unique as an ordered pair. Indeed both the cross difference and the cross sum between two candidate pairs have absolute value below $p$, and the cross sum is positive. Uniformly in $p,y,Y$,

```math
 C_p(y)=
 \begin{cases}
 \sigma^2/(uv)+O(Y^{-1/2}), &u,v\text{ both odd},
 \\ -\sigma^2/(2uv)+O(Y^{-1/2}), &\text{one even},
 \\ O(Y^{-1/2}), &\text{no pair}.
 \end{cases}                                                         \tag{3}
```

Here and below a unit rational means $u=v=1$ when numerators and denominators have been made positive. Formula (3) includes this case.

To prove (3), expand $\log|1+r e^{2\pi i h/p}|$ for $r<1$ and take $r\uparrow1$. On the full residue field the distinct cosine frequencies are $1\le a\le(p-1)/2$. The coefficient at $a$ differs from $(-1)^{a-1}/a$ by $O(1/p)$. In fact the remaining terms at positive indices congruent to $a$ or $-a$ modulo $p$ form two alternating tails with first magnitudes at most $1/(p+a)$ and $1/(p-a)$. Abel's theorem gives the limits of the regrouped series. The constant coefficient is $(\ln2)/p$ by the zero mean on nonzero residues and $f(0)=\ln2$ on extending its definition. Parseval now approximates $f$ in normalized $L^2(\mathbb F_p)$ by

```math
            f_Y(h)=\sum_{a\le Y}\frac{(-1)^{a-1}}a\cos(2\pi a h/p)
```

with error $O(Y^{-1/2})$ and with bounded $L^2$ norm for both functions. Changing from the full-field average of the exact product back to the nonzero average costs $O(1/p)$. The full-field mean of $f_Y(h)f_Y(yh)$ is the sum of $(-1)^{a+b}/(2ab)$ over $1\le a,b\le Y$ with $a\equiv\pm by\pmod p$. If there is a pair, all solutions are $(a,b)=l(u,v)$. The remaining sum beyond $l\le Y/\max(u,v)$ has magnitude $O(1/Y)$. The two infinite sums are $\sum_{l\ge1}1/l^2=\pi^2/6$ and $\sum_{l\ge1}(-1)^l/l^2=-\pi^2/12$. This proves (3).

In particular there are absolute constants $A_0,A_1$ such that if $0<\tau\le1$, $p>A_0\tau^{-4}$ and $|C_p(y)|\ge\tau$, then $y\equiv\pm u/v$ with $uv\le A_1/\tau$. Use $Y$ a sufficiently large constant times $\tau^{-2}$ to make the error less than $\tau/2$. The ratio can therefore be inferred from a correlation going to zero with the prime.

## An all-prime count at logarithmic width

Assume $x^s\ne\pm1$ for $1\le s<n$. For $Z\ge2$ let $N(Z)$ count such $s$ with $x^s\equiv\pm u_s/v_s$ for positive coprime $u_s,v_s$ with $u_sv_s\le Z$ and $p\nmid u_sv_s$. Then

```math
                           N(Z)\ll \log^2(2Z) .                        \tag{4}
```

Choose one ratio per hit. Split the time interval into intervals of length $L=\lfloor\log p/(8\log(2Z))\rfloor$. If $L<1$ the trivial bound $n\ll\log(2Z)$ suffices. Otherwise this uses $O(\log(2Z))$ intervals since $n\ll\ln p$. In one nonempty interval take the first hit $s_0$ and write $r_j=(u_{s_0+j}/v_{s_0+j})/(u_{s_0}/v_{s_0})$ for the other hits. The numerator times denominator of each reduced ratio is at most $Z^2$ and $r_j\equiv\pm x^j$. For $1\le i,j\le L$ among these hits, $r_i^j/r_j^i\equiv\pm1$ modulo $p$. The positive numerator and denominator after clearing fractions are individually at most $Z^{4L}$ and their sum is below $p$. Therefore $r_i^j=r_j^i$ in the positive rationals.

If there is any positive offset, its rational number differs from one by the order assumption. The vectors of prime valuations of the $r_j$ are positive scalar multiples of one another. Taking the primitive integral vector on their ray shows $r_j=r^{b_j}$ for one positive rational $r\ne1$ and distinct positive integers $b_j$. Their heights give $2^{b_j}\le Z^2$. Including the first hit costs just one more. This proves (4).

Take $Y=n^4$, and put $M=\min u_sv_s$ over the hits with $1\le s<n$ and $u_s,v_s\le Y$, with $M=\infty$ for an empty set. For large $p$ the size condition of (3) holds. Grouping these hits by $2^tM\le u_sv_s<2^{t+1}M$ and using (4) bounds the sum of their reciprocal heights by $O(\log^2(2M)/M)$. On the diagonal (3) gives $\sigma^2+O(n^{-2})$. Applying (3) on each off-diagonal and using the maximum absolute row sum gives

```math
 \|\Gamma-\sigma^2 I\|_{\rm op}
       \ll \frac1n+\frac{\log^2(2M)}{M},\qquad
 \|\Gamma-\sigma^2 I\|_{\rm op}\ge\frac{\sigma^2}{2M}-O(n^{-2}) .     \tag{5}
```

Both height terms are read as zero at infinity. The lower bound uses a single entry. In particular a fixed positive defect forces $M$ bounded in terms of the defect alone. A modular rational return $x^s\equiv\pm u/v$ of bounded numerator and denominator, different from $\pm1$, at $s\le Bn$ gives $\log|S_n(x)|\gg_B n$ with a constant also depending on the height bound. This is the existing all-prime moving-rational-return estimate, applied at the original multiplier. Using it with $B=1$ proves (1). [Moving rational returns, inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

## Restoring the original exponent from remote powers

Apply the inverse part of (3) to both inequalities (2). They yield positive reduced rationals $r,w$ with $x^{kd}\equiv\pm r$, $x^{(k+1)d}\equiv\pm w$, and numerator times denominator at most $A_1e^{Ck}$ and $A_1e^{C(k+1)}$, respectively. The size hypotheses on $p$ hold uniformly for large enough $p$. One has $r^{k+1}/w^k\equiv\pm1\pmod p$. Its numerator and denominator before reduction are at most $\exp[2Ck(k+1)+(2k+1)\log(2+A_1)]$. Choose $c_C$ small enough that their sum is below $p$. Positivity excludes equality to minus one, and the modular congruence then forces exact rational equality $r^{k+1}=w^k$.

It follows on setting $z=w/r$ that $z^k=r$, $z^{k+1}=w$, and $x^d\equiv\pm z$. Its numerator times denominator is at most $e^C\max(1,A_1)$. It differs from one by the order assumption. The short return at $d$ gives the desired growth with the same all-prime estimate. More generally two lags $kd,ld$ with $\gcd(k,l)=1$ give the same conclusion using Bézout, provided both measurements are at least $e^{-Ck},e^{-Cl}$ and $kl\le c'_C\log p$, with $k,l\ge1$ and sufficiently small $c'_C$ for both the inverse estimates and the height comparison. Here one assumes the order exceeds $2\max(k,l)d$.

For example fix the original multiplier $x=3$, take $d=1$ and $k\to\infty$ with $k=o(\sqrt{\ln p})$. The orders exceed $2(k+1)$ for large $p$ since $3^{2(k+1)}<p-1$. Using $Y=3^{3(k+1)}$ in (3) gives $C_p(3^k)=(1+o(1))\sigma^2/3^k$ and the analogous estimate at $k+1$. Thus exponentially decreasing correlations at two growing lags can certify growth at the starting multiplier. This example verifies the scale of the hypothesis; the subset sums at rational multipliers also have direct treatments.

## A pointwise error bound down to polynomial scales

There is a sharper error term in (3). On the full residue field the map $a\mapsto b=|ay|_p$ permutes the positive frequencies through $(p-1)/2$, where $|\cdot|_p$ is the absolute value of the least signed representative. Replacing the exact cosine coefficients by $(-1)^{a-1}/a$ costs $O((\log p)/p)$ in the product sum, by the uniform alias estimate and the permutation. Among the terms omitted by truncating either coordinate at $Y$, those with $a\le Y<b$ cost at most $(1+\log Y)/Y$, and the reversed case has the same bound. For $a,b>Y$ use $2/(ab)\le1/a^2+1/b^2$ and the permutation once more. Thus the error in every case of (3) is $O(\log(2Y)/Y)$. In particular its inverse holds for $p\gg \tau^{-2}\log^2(2/\tau)$, by taking $Y$ a sufficiently large constant times $\tau^{-1}\log(2/\tau)$.

One may take $Y=\lfloor\sqrt p/3\rfloor$ in (5), replacing its $1/n$ error by $O(n\log p/\sqrt p)$ and its $n^{-2}$ error by $O((\log p)/\sqrt p)$. Write $`D=\|\Gamma-\sigma^2 I\|_{\rm op}`$. If $D<1/2$ exceeds a sufficiently large constant times $n\log p/\sqrt p$, then $M\ll D^{-1}\log^2(2/D)$ by (5). Applying the moving-return bound with $u+v\le M+1$ gives

```math
 -\frac1n\log\max_z\Pr\left(\sum_{i\lt n}\xi_i x^i=z\right)
 \gg \frac{\log(2+\log(1/D))}{\log(2/D)}
```

for independent fair bits $\xi_i$, with the same order assumption as (1).

## One remote observation on a dyadic interval of primes

For each $\epsilon>0$ there is $a>0$ such that for all sufficiently large $X$, outside $O_\epsilon(X^\epsilon)$ primes $X\le p<2X$, every $x$ of order at least $(\log_2p)(\log_2\log_2\log_2p)$ satisfies

```math
  \max_{1\le s\le X^a}|C_p(x^s)|\ge X^{-a}
                  \quad\Longrightarrow\quad |S_n(x)|>X^a.             \tag{6}
```

The powers being measured can lie far beyond the end of the length-$`n`$ word. The conclusion counts ordinary sums in that original word. The order cutoff and exceptional-prime quantifier are those of the finite-field formulation. [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

Here is a more precise count for nonunit rational returns. Set $T\ge1$, $0<\tau\le1$, $Z=\lceil A_1/\tau\rceil$, and suppose $X$ is sufficiently large compared with $\tau^{-2}\log^2(2/\tau)$ and $Z<X$. Write $\rho_n(x)$ for the probability that two independent fair words have the same sum. For $\beta>0$, the number of primes in the dyad admitting some $x,s$ with $1\le s\le T$, $x^s\ne\pm1$, $|C_p(x^s)|\ge\tau$, and $\rho_n(x)>2^{-n}+\beta$ is at most a constant times

```math
 \frac{T Z\log(2Z)}{\beta}\,
 \frac{T\log(2n_*)+n_*\log(2Z)}{\log X},\qquad
 n_*=\lfloor\log_2(2X)\rfloor+1.                                     \tag{7}
```

Split the dyad by its at most two possible widths $n$. Subtract two independent fair bit polynomials to form $W$. The event $W=0$ has probability $2^{-n}$. For a positive reduced rational $u/v\ne1$ and either sign, set $F=vT_0^s\pm u$ with polynomial variable $T_0$. Every nonzero root of a nonzero $W$ is an algebraic unit, since removing its initial power of $T_0$ leaves both extreme coefficients equal to $\pm1$. No root of $F$ is an algebraic unit, since its $s$-th power would be a rational unit. Their resultant is therefore a nonzero integer. Hadamard's determinant bound on the Sylvester matrix gives

```math
  \log|\mathop{\rm Res}(F,W)|
  \le (s/2)\log(2n)+n\log(u+v).
```

For each candidate prime choose one witnessing multiplier, lag and signed rational from the inverse to (3). For fixed $F,W\ne0$, every chosen prime with $W(x)=0$ divides this resultant and costs at least $\log X$. Average the count over $W$, and then sum over $s$, the two signs, and the $O(Z\log(2Z))$ positive pairs with $uv\le Z$. At a chosen prime the nonzero word-difference event contributes more than $\beta$. This proves (7). The same proof bounds the number of prime–multiplier pairs: distinct common roots modulo a single prime give at least that much nullity in the Sylvester matrix, hence that much valuation of its nonzero determinant.

It remains to include the case $x^s=\pm1$. Here the order $q$ satisfies $q\le2T$. At the stated lower cutoff for $q$, one has $\min(\varphi(q),n)\ge c_0 n$ with an absolute positive constant $c_0$. Indeed $\varphi(q)\gg q/\log\log(3q)$, the right side is eventually increasing, and the cutoff is asymptotic to $n\log\log n/\log 2$. The first $\min(\varphi(q),n)$ binary digits have distinct sums at a primitive complex $q$-th root. Conditioning on all the other bits and on the second word gives $\Pr(\Phi_q\mid W)\le2^{-c_0 n}$. [Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=25)

On the complementary event, the integer $|\mathop{\rm Res}(\Phi_q,W)|$ lies between one and $n^{\varphi(q)}$ by evaluation at the primitive roots. Every chosen prime of exact order $q$ with $W(x)=0$ divides it, since $q\mid p-1$. Thus the number with $\rho_n(x)>2^{-c_0 n}+\beta$ and some eligible order $q\le 2T$ is $`O(\beta^{-1} T^2\log(2n_*)/\log X)`$. A previous cyclotomic calculation gives a sharper native collision bound for general orders $q/n\to\infty$. [High-order roots of unity](../../solved-conjectures/research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

Finally put $T=\lfloor X^a\rfloor$, $\tau=X^{-a}$ and $\beta=X^{-a}/2$. Choose $0<a<\min(\epsilon/5,c_0/2,1/8)$. The count in (7) is $X^{4a+o(1)}$ and the additional cyclotomic count is $X^{3a+o(1)}$. Outside these exceptions, an observed correlation implies $\rho_n(x)<X^{-a}$ for large $X$. Cauchy–Schwarz gives $|S_n(x)|\ge1/\rho_n(x)$, proving (6).

The obstruction to finishing the counting problem is explicit. At each prime and the parameters of (6), at most $O(T^2Z\log(2Z))=X^{3a+o(1)}$ multipliers can register a correlation of this size at any tested power. Indeed each target rational gives at most $s$ solutions of each signed power congruence at lag $s$, including the unit target. Almost every multiplier therefore has small two-point correlations at every tested lag. Proving exponential growth at eligible multipliers with that property is still required.
