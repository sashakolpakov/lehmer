# Forcing angular energy into a prescribed divisibility pattern

The short angular estimate has a version for an arbitrary function of the gcd of the frequency with a chosen modulus. It gives a lower bound even on an individual rare pattern. The cost depends on the absolute sum of the Fourier coefficients of the function. We use the rotated roots on **both sides** of the prime comparison.

## A lower bound for each pattern

Let $P$ be the minimal polynomial of an algebraic unit of degree $d$ with $H=\ln M(P)>0$, such that distinct conjugates have no root-of-unity quotient. Put

~~~math
      s_n=\sum_{P(z)=0}\left(\frac{z}{\max(1,|z|)^2}\right)^n,
      \qquad S_f(K)=\sum_{1\le n\le K}\frac{|s_n|^2}{dn}|f(n)|^2 .
~~~

Let $f$ be any real function of $\gcd(n,Q)$ for some integer $Q\ge1$, normalized to have mean square one on uniform residues modulo $Q$. Write

~~~math
       f(n)=\sum_{\theta\in Q^{-1}\mathbb Z/\mathbb Z}
                          c_\theta e^{2\pi i n\theta},
       \qquad \rho=\left(\sum_\theta|c_\theta|\right)^2 .
~~~

The coefficients are real and constant on angles of each given order. Parseval gives $`\sum_\theta c_\theta^2=1`$ and $1\le\rho\le Q$. Use the parameters

~~~math
     h=\rho H,\qquad D=\rho d,\qquad
     Z=(9/(4h))^{1/3},\qquad L=\ln Z,\qquad W=ZL .
~~~

**Theorem.** Suppose $h\to0$ and the number of distinct prime factors of $Q$ is $o(Z^2)$. For $R=\lceil DZ^3L^2\rceil$ and every fixed $`0<\lambda\le1`$,

~~~math
 \boxed{\displaystyle
        S_f(R)\ge(1-o(1))W,\qquad
        S_f(DZ^{\lambda-1})\ge (4^{-1/3}\lambda-o(1))W.}             \tag{1}
~~~

The parameters may all vary. There is **no upper bound on the degree** in the hypotheses. For an event of ordinary density $\pi>0$ take its indicator divided by $\sqrt\pi$. The conclusion on the event itself is obtained by multiplying the lower bounds by $\pi$.

* For the event $b\mid n$ we have $\pi=1/b$ and $\rho=b$. For its complement, $\pi=1-1/b$ and $\rho=4(1-1/b)$ for $b\ge2$.
* For a specified pattern of which primes in a finite list divide $n$, take $Q$ to be their product. If $A$ denotes the primes required to divide and $B$ those forbidden, then

~~~math
       \pi=\prod_{p\in A}\frac1p\prod_{p\in B}(1-1/p),\qquad
       \rho=\prod_{p\in A}p\prod_{p\in B}4(1-1/p).
~~~

Indeed the Fourier norms multiply across coprime moduli by the Chinese remainder theorem. For example, forbid the first $\lfloor c\ln(1/H)\rfloor$ primes with any fixed $`0<c<1/\ln4`$. Here $h$ tends to zero at least as fast as a positive power of $H$ and the prime-count hypothesis holds. The lower bound at $R$ tends to infinity even on this event of vanishing density, since the $`i`$th prime is at least $i+1$ and hence $`\pi\ge1/(1+|B|)`$.

For an ordinary binary word of length $`\lceil\log_2 p\rceil`$ at a multiplier of order at least that length, a sequence with log support per bit $g\to0$ gives [such units](../2026-12-21/a-simultaneous-inequality-for-all-rational-power-ratios-and-rotations.md#transfer-to-the-original-prime-and-to-fixed-powers) with $H\le g$. Consequently one conflicting upper bound for a single allowed choice of pattern at every sufficiently small record would prove uniform growth. The lower bound by itself leaves this open.

## Passing to nonnegative coefficients

Write $`g(n)=\sum_\theta |c_\theta|e^{2\pi i n\theta}`$ for the remainder of the proof. Use the [minorant weights and resultant estimate (2)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff),

~~~math
       w_n(t)=n\int_0^1\frac{r^{n-1}-r^{2t-n-1}}{(1+r^t)^2}\,dr
             \quad(1\le n\lt t),\qquad w_n(t)=0\quad(n\ge t).
~~~

They increase with $t$, lie between zero and one, and $`w_{pn}(pt)=w_n(t)`$. Let $`E_f(t)`$ be the sum defining $`S_f(t)`$ with the extra factor $`w_n(t)`$, and likewise for $g$. For integral $t$ the [rotation comparison (7)](the-divisibility-law-at-a-small-angular-energy.md#testing-the-residual-vector-with-rotations) gives

~~~math
               E_f(t)\ge E_g(t)-2(2h+D(\ln2)/t).                    \tag{2}
~~~

Only the first three bounds in that comparison are used. They require no assumption on the size of the energy. Explicitly $g^2-f^2$ has nonnegative Fourier coefficients, zero constant term and value at zero at most $2\rho$. On each nontrivial orbit of rotations the mean pairing is at most $2H+d(\ln2)/t$ by the nonzero integral product of resultants.

## Frobenius with the same rotations at every prime

For a positive integer $a$ coprime to $Q$ use the vector

~~~math
            v_a(t)_n=s_{an} g(an)\sqrt{w_n(t)/(dn)}.
~~~

For $a=1$ its squared norm is $`E_g(t)`$. Since multiplication by $a$ permutes angles of each order, $g(an)=g(n)$. For distinct primes $p,q$ not dividing $Q$ we claim

~~~math
 \begin{aligned}
   \langle v_1(t),v_p(t)\rangle
      &\le (1+p)h+D(\ln2)/t-\ln p,
   \\ \langle v_p(t),v_q(t)\rangle
      &\le (p+q)h+D(\ln2)/t,
   \\ \|v_p(t)\|^2&\le E_g(pt)+2ph+D(\ln2)/t .
 \end{aligned}                                                       \tag{3}
~~~

To prove the first two, rotate all roots of the powered polynomial at $a$ by each $\theta$, with weight $`|c_\theta|`$. Roots in different power lists cannot agree after rotation. A torsion quotient across those lists would give conjugate powers with different largest conjugate moduli after killing the torsion. The products of resultants over each Galois orbit of pairs of angles are therefore nonzero rational algebraic integers. The weights are constant within each orbit. In the first pairing the equal-angle terms alone supply at least $d\ln p$ in the weighted log absolute resultant. Their total weight is one, and the powered polynomial at $p$ is congruent to $P$ modulo $p$ by Frobenius. This proves the first two inequalities by summing the minorant with its degree and measure errors multiplied by $\rho$.

For the last inequality, take the weighted original rotations at width $pt$ and pair them against their translates by $j/p$, for $`0\le j<p`$. The sum of these pairings is $`\|v_p(t)\|^2`$ by Fourier orthogonality and the scaling identity. At $j=0$ it is $`E_g(pt)`$. All other lists are disjoint from the original rotations, by the torsion hypothesis for different roots and $p\nmid Q$ for the same root. Summing over $j\ne0$ completes the Galois orbits. The same resultant argument bounds the remaining total by $(p-1)(2h+D(\ln2)/(pt))$, proving (3).

## Two widths before the Tauberian step

Put $T=\lceil DZ\rceil$ and $k=\lceil D\rceil$. Let $`b=S_g(R)/W`$ and $`a=S_g(k)/W`$. We show

~~~math
           b\ge1-o(1),\qquad a\sqrt b\ge1-o(1)
                              \quad\text{when } b=O(1).              \tag{4}
~~~

For bounded $b$ take all primes $p\le Y=cZ^2L$ outside the divisors of $Q$, for any fixed $c>0$. Use $`u_p=(1-p/Y)/Z`$. We have $pT\le R$ eventually. Removing $o(Z^2)$ primes does not change the [four prime weight asymptotics](the-divisibility-law-at-a-small-angular-energy.md#a-prime-average-and-the-part-left-over). Put $`V=\sum u_p v_p(T)`$. The last two bounds in (3) give

~~~math
              \|V\|^2\le(cb/6+3c^3/32+o(1))W .
~~~

In the central vector $`v_1(T)`$ multiply the coordinates below $k$ by $`w_n(k)/w_n(T)`$, putting all others to zero. The resulting vector has squared norm at most $`E_g(k)\le aW`$ by monotonicity. Its pairing with $`v_p(T)`$ is the first one in (3) at width $k$, hence the pairing with $V$ is at most $-(c/2-o(1))W$. Indeed the extra cost in each pairing is $O(1)$ and $`\sum u_p=O(Z)`$. Thus

~~~math
                   a(cb/6+3c^3/32+o(1))\ge c^2/4-o(1).
~~~

First $c=1$ gives a positive lower bound on $b$ since $a\le b$. Then taking $c=4\sqrt b/3$, or passing to limits before this choice, proves (4). This proves the lower bound on $b$ in general by considering bounded subsequences.

## Retaining the logarithm below the degree

For $n>0$ set $`a_n=|s_ng(n)|^2/(dD)`$, extend evenly and put $`a_0=1`$. These are Fourier coefficients of a probability measure on the circle. Indeed take the normalized sum of the folded Poisson probabilities rotated by the angles with weights $`|c_\theta|`$, and convolve with its reflection. The square of the normalizing mass is $d^2\rho=dD$.

Write $`V(t)=\sum_n (1-|n|/t)_+ a_n`$ in this section and put

~~~math
      G(x)=D\int_1^x \frac{V(u)-1}{u^2}\,du
           =D\sum_{1\le n\le x}a_n(1/n-2/x+n/x^2)\le S_g(x).
~~~

For real $x\ge t\ge2$,

~~~math
    S_g(x)\le G(t)+
        \frac{D V(t)}{\lfloor t\rfloor}
                    \big(\ln(x/t)+C\big).                            \tag{5}
~~~

In fact $V(u)\le (1+u/\lfloor t\rfloor)V(t)$ for $u\ge t$ by the [integer Fejér kernel comparison](../2026-12-22/a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#recovering-local-mass-from-a-long-sum). Integrate from $t$ to $x$ and bound $`S_g(x)-G(x)`$ by $2D V(2x)/x$.

For $x=k$ or $x=R$ suppose $`S_g(x)\ge cW`$ for a fixed $c>0$. Write $`t_0=D/Z`$ and $K=DZ^{\lambda-1}$. Then $`t_0\to\infty`$, by the [degree bound](../2026-12-22/the-next-term-in-the-prime-cycle-growth-bound.md) or the [one-variable estimate](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md). On $`t_0\le t\le K`$ equation (5) implies with $A(t)=\ln(x/t)+C$,

~~~math
  \frac{dG}{d\ln t}=\frac Dt(V(t)-1)
       \ge \frac{cW-G(t)}{A(t)}-O_c(W/t)-D/t .
~~~

If $G(t)>cW$ this follows by monotonicity. Otherwise use $\lfloor t\rfloor/t\ge1-1/t$. Divide by $A(t)$ to bound the derivative of $(G(t)-cW)/A(t)$ from below. Integrating and using $A(K)\le A(t)$ and $`G(t_0)\ge0`$ gives

~~~math
       S_g(K)\ge cW\frac{\ln(K/t_0)}{\ln(x/t_0)+C}
                                  -O_c(W/t_0+D/t_0).
~~~

The loss is $o(W)$. The two choices of $x$ have denominators asymptotic to $L$ and $4L$ respectively. Thus along any subsequence with finite limit $`b_0`$ for $b$, (4) gives

~~~math
       \liminf \frac{S_g(K)}W
            \ge \lambda\max(b_0^{-1/2},b_0/4)
            \ge 4^{-1/3}\lambda .
~~~

If $b\to\infty$, the choice $x=R$ gives an arbitrarily large lower bound instead.

Finally $`w_n(t)\ge1-O(n/t)`$ for $`n<t`$ by integration using $(1+r^t)^{-2}\ge1-2r^t$. Thus $`E_g(\lfloor K\rfloor)`$ retains the full lower limit just proved with any $`0<\lambda'<\lambda`$ in place of $\lambda$. Apply (2) and let $\lambda'$ increase to $\lambda$. At $R$, (4) applies directly with $`b=E_g(R)/W`$ instead of $`S_g(R)/W`$, since the diagonal estimate used only $`E_g(pT)\le E_g(R)`$ and the central vector has squared norm at most $`E_g(k)\le E_g(R)`$. The same optimization gives $`E_g(R)\ge(1-o(1))W`$. This proves both assertions in (1).
