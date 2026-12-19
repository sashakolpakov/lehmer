# All short strides at one near-minimum in the original prime

One can remove the power collisions simultaneously at a cost negligible compared with the drop on doubling. We keep the prime and the bit length. The new multiplier is a power of the old one times a root of unity of small order. The price is that the new multiplier need only be close to the minimum.

## The finite conclusion

For $n=2^j$, minimize the number of ordinary binary sums on the first $n$ powers over primes $p$ of bit length $n$ and multipliers $x$ of order at least $n$. All powers start at exponent zero. Write $L_m(z)$ for the natural log count at width $m$ and put

~~~math
         S=L_n(x),\qquad \rho=S/n,\qquad Q=2S-L_{2n}(x).
~~~

For a finite nonempty set $I$ of positive integers let

~~~math
       W(I)=\sum_{v\in I}v,\qquad
       V_y(I)=\ln\#\left\{
          \left(\sum_{i=0}^{n-1}b_i y^{vi}\right)_{v\in I}
                                     : b_i\in\{0,1\}\right\}.
~~~

The bits are the same in all coordinates.

**Theorem.** If uniform exponential growth fails, there are infinitely many $j$ with $\rho\to0$ on which the following holds for **every** minimizing pair. We have

~~~math
       \max\left\{\frac{S}{j(\ln j)^2},\frac{n(\ln j)^3}{j^4}\right\}
                           \ll Q\ll S/j.
~~~

There is a multiplier $y=\eta x^m$ in the same field, of order at least $n$, with $1\le m\ll j$ and $`\mathop{\mathrm{ord}}(\eta)\ll j^6`$, such that

~~~math
       L_n(y)=S+o(Q),\qquad
       2L_n(y)-L_{2n}(y)=Q+o(Q).                                      \tag{1}
~~~

For absolute $c,C>0$, simultaneously for **all** nonempty $I$ with $\rho W(I)\le c$,

~~~math
 \boxed{\displaystyle
    (S-Q-o(Q))W(I)\ \le\ V_y(I)
      \ \le (S-Q+o(Q))W(I)+C |I|Q .}                                    \tag{2}
~~~

Consequently, uniformly when $W(I)/|I|\to\infty$,

~~~math
       \frac{S W(I)-V_y(I)}{Q W(I)}\longrightarrow1 .                 \tag{3}
~~~

This includes a single growing composite stride and the entire interval $1,\ldots,\lfloor\sqrt{c/\rho}\rfloor$. For fixed average stride the lower bound remains in force. Thus the same bits must give almost the sum of the separate log counts throughout this range. There is no condition on the prime factors or common divisors of the strides.

For comparison, the [earlier simultaneous test](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-simultaneous-estimate) kept the exact minimum and had a divisor correction for general composite strides. The conclusion here concerns a possibly different multiplier at distance $o(Q)$ in log count. It also uses the actual bit length.

## Removing the collisions

Take the [irreducible selection at the original prime](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime). Write $\alpha$ for the minimizing unit, $P$ for its minimal polynomial, $d$ for its degree, $H=\ln M(P)$ and $T=\ln(1/\rho)$. We have

~~~math
       S=nH+Q+o(Q),\qquad d\ll Q\rho^{1/3}/T,\qquad d\ln n=o(S).
~~~

For any unit $\gamma$ of degree $e$ with minimal polynomial $F$ write

~~~math
  U_n(\gamma)=\tfrac12\sum_z\ln^+\left(\frac{\min(n,1/|\ln|z||)}e\right),
      \qquad A_n(\gamma)=E_F(n)+U_n(\gamma)
~~~

over its conjugates, with $1/0=\infty$ and $E_F$ the log shift volume in excess of the linear log measure. By the [full excess identity (9)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-entire-shift-excess-after-removing-the-cyclotomic-factors),

~~~math
                      A_n(\alpha)=Q+o(Q).                             \tag{4}
~~~

Start with $\gamma=\alpha$. Whenever two distinct conjugates of the current unit coincide at a power at most

~~~math
                      R=\lfloor \rho^{-4/3}\sqrt T\rfloor ,
~~~

choose the least such $q$. Use the [contraction theorem (1)](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison), with $r$ the fiber size. Its width requirement is uniform throughout because

~~~math
              Rd\ll Q/(\rho\sqrt T)\ll n/(j\sqrt T).
~~~

The case $r$ smaller than the least prime of $q$ cannot occur. It would give a unit of log measure at most $H/2$ and degree at most $d$. The [embedding bound](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) at width $n$ gives log count at most $nH/2+d\ln(2n)<S$. Here and below we use that $S$ is also the minimum over nontorsion units.

Thus we pass to the product $\gamma'$ within the fiber. Its degree is $e/r$ and its log measure is still $H$. Its conjugate moduli are the old ones raised to $r$, once per fiber. Therefore

~~~math
        U_n(\gamma')\le U_n(\gamma)/r+\tfrac{e}{2r}\ln r ,
       \qquad
        A_n(\gamma')\le A_n(\gamma)+C e(1+R H).
~~~

For the radial estimate use $\min(n,1/(r\lambda))\le\min(n,1/\lambda)$ and the new degree $e/r$. The degrees decrease at least geometrically, so this process terminates with a unit $\beta$ of degree $f$, minimal polynomial $B$ such that

~~~math
 \begin{aligned}
     \beta&=\xi\alpha^m,\quad m=d/f,\qquad
           \xi\in\mathbb Q(\alpha)\text{ a root of unity},
     \\ \ln M(B)&=H,\qquad
         \mathbb Q(\beta^v)=\mathbb Q(\beta)\quad(1\le v\le R),
     \\ A_n(\beta)&\le A_n(\alpha)+O(d(1+R H))\le Q+o(Q).
 \end{aligned}                                                         \tag{5}
~~~

Indeed each new unit is in the previous field and is a root of unity times the previous unit raised to the fiber size. The accumulated error is $O(Q/\sqrt T)$ in addition to the original error in (4). This summation works even if the number and orders of the contractions are unbounded.

The embedding bound applied to $\beta$ gives $f\ln(2n)\ge S-nH\sim Q$. In particular $m\ll j\rho^{1/3}/T$. Write $w$ for the number of roots of unity in $\mathbb Q(\alpha)$. By the [abelian subfield estimate (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate),

~~~math
        \varphi(w)\ll H(j/\ln j)^3 .
~~~

Here $\ln d\asymp j$ by the lower bound on $f$ and $\rho\gg(\ln j/j)^3$. Thus $w\ll j^6$ by $\varphi(w)\ge\sqrt{w/2}$, which follows by multiplying the prime-power inequalities.

### When every power preserves the degree

In fact the field equality in (5) holds at **all** positive exponents whenever $w\le R$. If the quotient of two conjugates of $\beta$ is torsion, use the same two embeddings extended to $\mathbb Q(\alpha)$. Their quotient on $\alpha$ must also be torsion by (5). Every such quotient for $\alpha$ has order dividing $w$ by the [power field formula (6)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-period-of-the-degree-losses) for the original exact minimum. The images of $\xi$ also have orders dividing $w$. Thus the two conjugates of $\beta$ coincide upon raising to $w$, impossible by (5) if they are distinct and $w\le R$.

In particular this conclusion holds on any subsequence with $\rho\le j^{-9/7-\epsilon}$ for fixed $\epsilon>0$. Indeed $\varphi(w)\gg_\delta w^{1-\delta}$ for every fixed $\delta>0$, by using $1-1/p\ge p^{-\delta}$ outside a fixed finite set of primes. The displayed bound on $\varphi(w)$ gives $w\ll_\delta (\rho j^3)^{1/(1-\delta)}$. For sufficiently small $\delta$ this is $o(R)$ in the indicated range, since $3-9/7=4(9/7)/3$.

## Preserving the excess and the prime

Write $L_s(\gamma)$ also for the log count at a native unit. The [projected cube upper estimate (5) and the radial bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) applied directly to $B$ give

~~~math
 \begin{aligned}
  S\le L_n(\beta)&\le nH+A_n(\beta)
                    +O(f(1+H+\ln(1+E_B(n)/f)))
                 \\ &\le nH+Q+o(Q)=S+o(Q).
 \end{aligned}                                                         \tag{6}
~~~

Here $f\le d=o(Q)$. In particular $A_n(\beta)\sim Q$. We check the second width separately because a support upper bound alone would only give one side of (1).

Use the [near-minimum theorem (2)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers) at width $2n$. Its hypotheses hold by (6), concatenation and the width-$`4n`$ minimum rate $\rho(1+O(1/j))$ from the selection. Write $F$ for the full gcd at $2n$, $H_F=\ln M(F)$ and $X_2=L_{2n}(\beta)-2nH_F$. The theorem gives

~~~math
        L_n(\beta)=nH_F+X_2+o(X_2).
~~~

We have $B\mid F$, so $H_F\ge H$ and $0<X_2\le(1+o(1))Q$. Any additional nontorsion factor would have log measure $O(Q/n)$ and degree $O(Q\rho^{1/3}/T)$ by the [shorter-width bound (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess). This bound only requires the full gcd estimates there at rate $L_{2n}(\beta)/(2n)\sim\rho$. Its root at width $n$ would have log count at most $O(Q)+O(jQ\rho^{1/3}/T)=o(S)$ by embedding, contradicting minimality. Thus $H_F=H$, $X_2\sim Q$, and $2L_n(\beta)-L_{2n}(\beta)=Q+o(Q)$.

The map $\mathbb Z[\alpha]\to\mathbb F_p$ with $\alpha\mapsto x$ extends to the full ring of integers with the same residue field. Indeed Hadamard on the power basis gives $`\ln|\mathop{\mathrm{disc}} P|\le d\ln d+2(d-1)H=o(\ln p)`$. Thus $p$ does not divide the index, and the reduction extends by clearing that index as denominator. Take $y$ to be the image of $\beta$ and $\eta$ that of $\xi$.

For $1\le v\le c/\rho$, any nonzero difference of binary readings at $\beta^v$ in width $n$ has absolute norm in $\mathbb Q(\beta)$ of log size at most

~~~math
                    f\ln n+nvH\le o(n)+cn<\ln p
~~~

for small absolute $c$. It cannot reduce to zero. The same argument with $2n$ and $v=1$ transfers both widths in (1). It also excludes order below $n$ at $y$ by testing two single powers. This proves (1) and transfers every joint partition used in (2), since the separate equality tests determine the joint partition.

## The same bits at every stride

Let $G_v$ be the minimal polynomial of $\beta^v$ for $1\le v\le c/\rho$. This range is inside (5). The polynomials have degree $f$, log measures $vH$, and are pairwise coprime since their log measures differ. By [interleaving (8) and the width comparison (9)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials),

~~~math
   E_{G_v}(n)\le E_B(2vn)+fvH
       \ll (E_B(n)+f)\left(1+\frac{\ln(2v)}{\ln(n/f)}\right)+fvH
       \ll Q .
~~~

Here $f\ll Q\rho^{1/3}/T$ ensures $\ln(n/f)\ge T$ eventually. The [recurrence bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) gives $L_n(\beta^v)\le nvH+O(Q)$ uniformly. Sum the single log counts for the upper bound.

For the lower bound every native joint relation is divisible by $\prod_{v\in I}G_v$, of log measure $HW(I)$. Apply the [joint projection and rounding argument (9)](the-joint-count-at-two-consecutive-minima.md#when-the-nontorsion-parts-are-disjoint). In detail the joint log count is at most $W(I)L_n(\beta)$ by inserting zeros and splitting into blocks. Hence the threshold $\tau=10^6\rho W(I)$ makes the half-width lattice active by the binary comparison there. It is sufficiently small for rounding when $c$ is small and dominates the common log measure by a factor of at least $10^6$. Shifting acts invertibly on the product of the unit rings. The cited proof therefore gives, with $D'$ the projection rank,

~~~math
      V_y(I)\ge nHW(I)+D'\big(\tfrac12\ln(1/\tau)-O(1)\big)
                    \ge nHW(I).
~~~

Together the bounds give $0\le V_y(I)-nHW(I)\le C|I|Q$. Substitute $nH=S-Q+o(Q)$ to obtain (2) and (3).

To deduce uniform growth one still has to exclude such joint counts. For instance it would suffice to prove $V_y(I)\le(S-Q-\epsilon Q)W(I)$ with fixed $\epsilon>0$ for one admissible list at every possible $y$ satisfying (1). The determinant comparison removes the correction from composite power collisions at this nearby multiplier. It does not give that additional loss.
