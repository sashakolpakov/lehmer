# A cyclotomic resultant test for flattening by binomial factors

Let $g$ be a monic integer polynomial of degree $d$. Write $R$ for any product of factors $1\pm T^m$ with $m\ge1$, and $h\ge1$ for an integer. Put $\gamma=(1+\sqrt5)/2$. For every odd positive integer $q$ such that $\Phi_q$ does not divide $g$,

```math
 \frac1h\log\max_{|z|=1}|g(z)^hR(z)|
 \ \ge\ \frac{\log|\mathop{\mathrm{Res}}(\Phi_q,g)|}{\varphi(q)}
       -\frac{\log\gamma}{q}\left(d+\frac{\deg R}{h}\right).       \tag{1}
```

Here $\Phi_q$ is the $q$-th cyclotomic polynomial and $\varphi$ is Euler's totient. The estimate remains effective when $R$ vanishes at every primitive $q$-th root. For even $q$, (1) holds with $2\log\gamma$ in the error.

In particular, a bound $`\|g^hR\|_\infty\le A^h`$ with $\deg R\le Bhd$ requires every odd-order resultant to satisfy

```math
 |\mathop{\mathrm{Res}}(\Phi_q,g)|^{1/\varphi(q)}
       \le A\,\gamma^{(1+B)d/q}.
```

## Proof

For a root $\alpha$ of $g$ in the closed unit disk replace the factor $T-\alpha$ by $1-\overline\alpha T$. For $|\alpha|>1$ write the original factor as $-\alpha(1-T/\alpha)$. The resulting polynomial $g_0$ has $|g_0|=|g|$ on the circle and, up to constants, each factor is $1-wT$ with $|w|\le1$. For $0<r<1$ and $|u|\le1$ the identity

```math
 |1-ru|^2-r|1-u|^2=(1-r)(1-r|u|^2)\ge0
```

compares radial and boundary values. Set $r=\gamma^{-2/q}$ and average over the primitive $q$-th roots $\zeta$. Applying the identity to the $d$ factors gives

```math
 \mathbb E_{\zeta}\log|g_0(r\zeta)|
 \ge \frac{\log|\mathop{\mathrm{Res}}(\Phi_q,g)|}{\varphi(q)}
          -\frac{d\log\gamma}{q}.
```

Consider one factor $1\pm T^m$ of $R$. If it is nonzero at a primitive $q$-th root, its product over the entire orbit is a nonzero integer. Its mean boundary logarithm is thus nonnegative. Radial comparison with $r^m$ bounds its mean logarithm at $r\zeta$ below by $-m\log\gamma/q$. If the factor vanishes, then $q\mid m$ because $q$ is odd, and its radial modulus is $1-r^m$. For $t=m/q\ge1$,

```math
 1-\gamma^{-2t}\ge1-\gamma^{-2}=\gamma^{-1}\ge\gamma^{-t}.
```

This gives the same lower bound. Sum over the factors and use the maximum principle for $g_0^hR$, whose boundary modulus equals that of $g^hR$. This proves (1). For even $q$ a vanishing factor has $m\ge q/2$. Take $r=\gamma^{-4/q}$ and use the same argument with $t=2m/q$.

## Irreducible examples with an unbounded cost

Fix any odd prime $\ell$ and let $q$ run through the products of odd primes up to $y$, omitting $\ell$. Take $g=\Phi_{q\ell}$, so $d=(\ell-1)\varphi(q)$. The primitive $q$-th root average of $\log|g|$ is exactly $\log\ell$. Indeed

```math
 \Phi_{q\ell}(T)=\frac{\Phi_q(T^\ell)}{\Phi_q(T)},\qquad
 |\Phi_{q\ell}(\zeta)|=\ell\,
          \frac{|\Phi_q'(\zeta^\ell)|}{|\Phi_q'(\zeta)|}.
```

The derivatives cancel in the orbit product because $\ell$ permutes the primitive roots by exponentiation. Also $d/q\to0$ by divergence of the sum of reciprocal primes. Consequently, for each fixed $B$,

```math
 \liminf_{y\to\infty}
 \ \inf_{h\ge1,\ \deg R\le Bhd}
    \frac1h\log\|\Phi_{q\ell}^hR\|_\infty\ \ge\ \log\ell .
```

Equivalently, for any fixed $A<\ell$, flattening to $A^h$ requires

```math
 \frac{\deg R}{hd}\ge
     \frac{q}{d}\,\frac{\log(\ell/A)}{\log\gamma}-1
     \ \longrightarrow\ \infty .
```

Arbitrarily large choices of $\ell$ rule out universal $A,B$ on the class of all monic reciprocal irreducibles of measure one. These examples have simple roots. Their angular distributions even converge to uniform measure: for fixed nonzero Fourier index $k$ the sum of the $k$-th powers of the primitive roots has magnitude at most $\gcd(q\ell,k)\le|k|$, by the Ramanujan sum formula for squarefree orders. All their roots are torsion, so the proposed estimate for nontorsion collision factors with root-of-unity quotients removed remains open. Inequality (1) applies to those factors at every $q$.

## A probability measure for the finite dual program

Use the smoothing radius $r_0=e^{-1/d}$, modes through $N=d^2$ and grid of $d^3$ equally spaced angles from the finite program. Suppose $q$ is odd, $q\ge d$, and $\Phi_q$ does not divide $g$. Push equal masses on the primitive $q$-th root angles to their nearest grid points. If $\tau=\log M(g)$, this distribution certifies

```math
 L_B(g)\ge
    \frac{\log|\mathop{\mathrm{Res}}(\Phi_q,g)|}{\varphi(q)}
           -\tau-\frac{1+B}{2}
           -O\!\left((1+B)/d\right).                                 \tag{2}
```

To see this, first use the primitive angles before projection and allow arbitrary real nonnegative weights on the binomials, of total degree at most $Bd$. The radially smoothed log modulus of $g_0$ averages at least the normalized log resultant minus $1/2$. A nonvanishing binomial costs at most $m/(2d)$ by the previous radial comparison. A vanishing one has $m/d\ge1$ and $1-e^{-m/d}\ge e^{-m/(2d)}$, since $1-e^{-1}>e^{-1/2}$. Thus the smoothed average after subtracting the constant term $\tau$ has the asserted lower bound before the error in (2). Its Fourier coefficients in the real logarithmic series have absolute values at most $`(1+B)d\,r_0^n/n`$. Truncating past $d^2$ costs $O((1+B)e^{-d})$, and the truncated angular derivative is at most $(1+B)d^2$. Projection through distance at most $\pi/d^3$ gives (2), uniformly in the factor weights. This supplies one feasible dual measure simultaneously for all choices in the primal.

For the irreducible examples above, $q\ge d$ eventually and $\tau=0$. The finite dual values therefore also grow without an absolute bound across these examples, at each fixed degree budget $B$.

## An upper bound when every root has infinite order

Suppose $g$ has no root of unity and $0<\tau=\log M(g)\le1$. For every positive integer $q$ and integer $J\ge2$,

```math
 \log|\mathop{\mathrm{Res}}(\Phi_q,g)|
      \le \frac{d\log J}{J-1}+\frac{q(J+1)}{3}\,\tau .               \tag{3}
```

Indeed, take $V_J(T)=\prod_{j=1}^{J-1}(1-T^j)^{J-j}$. For $|T|=1$ its absolute value is the Vandermonde determinant in the $J$ points $1,T,\ldots,T^{J-1}$. Hadamard's inequality gives $`\|V_J\|_\infty\le J^{J/2}`$. The polynomial $V_J(T^q)$ contains $\Phi_q$ to multiplicity $J(J-1)/2$, and its degree is $qJ(J-1)(J+1)/6$. Every other cyclotomic factor has nonzero integer resultant with $g$. Thus its total absolute resultant with $g$ is at least $`|\mathop{\mathrm{Res}}(\Phi_q,g)|^{J(J-1)/2}`$. The maximum principle applied inside and outside the circle bounds the same total by $J^{dJ/2}M(g)^{qJ(J-1)(J+1)/6}$. Division gives (3).

One can bound all orders in the normalization of (1). For an absolute constant $C$,

```math
 \sup_{q\ge1}
 \frac{\log|\mathop{\mathrm{Res}}(\Phi_q,g)|}{\varphi(q)(1+d/q)}
 \le C\left(\tau+d^{-1/2}
       +\log\log(3d)\sqrt{\tau\log(2/\tau)}\right).                    \tag{4}
```

For $q\le d^2$, choose $J=1+\lceil\sqrt{\log(2/\tau)/\tau}\rceil$. Both $\log J/(J-1)$ and $\tau(J+1)/3$ are $O(\sqrt{\tau\log(2/\tau)})$. After normalization (3) loses at most $q/\varphi(q)\ll\log\log(3d)$ on this range. [Rosser and Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=9)

For $q>d^2$ use $`|\mathop{\mathrm{Res}}(\Phi_q,g)|\le\|\Phi_q\|_\infty^d M(g)^{\varphi(q)}`$. On moving radially to radius $e^{-1/q}$, the factor-by-factor comparison bounds $`\|\Phi_q\|_\infty`$ by $e^{1/2}$ times its maximum on the smaller circle. There the Möbius product for $\Phi_q$ bounds each of its $2^{\omega(q)}$ binomial factors or inverses by $2q$, where $\omega(q)$ counts distinct prime divisors. Indeed $1-e^{-1/q}\ge1/(2q)$. Consequently $`\log\|\Phi_q\|_\infty/\varphi(q)\ll q^{-3/4}`$. To obtain this exponent, use $q/\varphi(q)\le2^{\omega(q)}$ and $2^{\omega(q)}\ll q^{1/16}$, the latter by absorbing the finitely many primes smaller than $2^{16}$ into an absolute constant. This bounds the large-order expression in (4) by $\tau+O(d^{-1/2})$.

In particular, along any sequence with $d\to\infty$ and $\tau\log(2/\tau)(\log\log(3d))^2\to0$, the left side of (4) tends to zero. In that regime the primitive-order resultant condition from (1) is automatically satisfied for any fixed $A>1$ and $B\ge0$ at large degree. The finite dual program also tests measures supported on selected parts of those orbits and on unrelated angles. Controlling all those measures remains open.
