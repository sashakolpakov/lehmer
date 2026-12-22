# The binary count at a polynomial distance from the Abel scale

## A lower bound without an equality hypothesis

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$. Suppose $H=\ln M(P)\to0$. Put

~~~math
   Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad X=dZL,\qquad
   n=\lceil d Z^4 L^2\rceil,\quad \gamma=4^{-1/3}.
~~~

Let $`E_F(v)`$ be the log volume of the first $v$ coefficient shifts of a monic unit polynomial $F$ minus $`vH_F`$, where $`H_F=\ln M(F)`$. Write

~~~math
 \begin{gathered}
       s_j=\sum_{P(z)=0}\left(\frac z{\max(1,|z|)^2}\right)^j,\qquad
       \sigma=\frac1X\sum_{1\le j\le d}\frac{|s_j|^2}{j},
       \\ T=\frac{2E_P(n)}X,\qquad T_N=\frac{2E_P(N)}X,\qquad
       U=\ln(1/H_\parallel(\alpha)),
 \end{gathered}
~~~

where $`H_\parallel`$ is the [minimum over units in the same field satisfying a power relation](a-power-saving-in-the-degree-of-a-collision-polynomial.md#the-estimate). In particular $U\ge3L-O(1)$.

At any complex root of $P$, or any root modulo a prime of bit length at least $N$, take the first $N$ powers starting at one. Let $`W_N`$ be the log number of distinct ordinary subset sums or minus the log probability of agreement of two independent fair sums.

**Theorem.** There is an absolute constant $C$ such that whenever $T=O(1)$ and $X U^C\le N\le n$,

~~~math
 \boxed{\displaystyle
        (T_N-\sigma)_++\frac1{\sqrt T}-o(1)
            \ \le\ \frac{2(W_N-NH)}X\ \le\ T_N+o(1) .}               \tag{1}
~~~

Here $T\ge1-o(1)$ by the [long determinant lower bound](recovering-the-ordinary-binary-count-from-the-angular-sum.md#the-lower-bound-without-a-degree-record). The [earlier estimate (2)](the-binary-count-across-an-interval-of-widths.md#a-count-from-one-angular-measurement) has a factor tending to zero on the second term as $\ln(N/d)/L$ decreases to one. It has no condition on $U$.

## The Abel limit

Put $K=\lfloor d/(\gamma Z)\rfloor$. Suppose

~~~math
          \mathcal A=\frac K{d^2}\sum_{j\ge1}
                  \frac{|s_j|^2}j\,2^{-j/K}\longrightarrow\ln2 .
~~~

Then throughout the interval of (1),

~~~math
 \boxed{\displaystyle
          W_N=NH+\left(\frac{\gamma}{2}\frac{\ln(N/d)}L+o(1)\right)X .}
                                                                         \tag{2}
~~~

Indeed the [equality calculation](the-binary-count-across-an-interval-of-widths.md#equality-throughout-the-interval) gives $T\to4\gamma$, $\sigma\to\gamma$, and $`T_N\to\gamma\lambda`$ on subsequences with $\ln(N/d)/L\to\lambda>1$. At $\lambda=1$, monotonicity and the calculation for each fixed $\lambda'>1$ give $`\limsup T_N\le\gamma`$. Now (1) and $1/\sqrt{4\gamma}=\gamma$ give (2) in both cases.

For a degree record $`H_\parallel(\alpha)=H`$ by definition, since the candidates all have degree at most $d$. Thus a width $N=\lceil dZ L^A\rceil$ with any sufficiently large fixed $A$ suffices for $`W_N=(\gamma/2+o(1))X`$ under the Abel limit. This also holds if $U=O(L^b)$ for fixed $b$ and $A$ is sufficiently large depending on $b$. The [bound without the field test](the-count-when-the-width-exponent-tends-to-one.md#a-shrinking-interval) requires $\ln(N/(dZ))\ge L^{1-\kappa}$ in this boundary regime. Neither bound reaches $N\asymp X$.

## A divisor of small degree at the given width

For $dZ^2\le N\le n$ the earlier estimate gives (1) by subsequences, since $g(1)=1$ there. Take $N\le dZ^2$ below, so $NH=o(X)$. Use the [single logarithm collision estimate](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length) and the [common factor and transfer argument (4)](the-binary-count-across-an-interval-of-widths.md#identifying-a-polynomial-at-the-shorter-width).

In detail, let $u$ be collision entropy, $t=X/N\le U^{-C}$ and $\ell=\ln(1/t)$. The projected cube estimate for $P$ gives $`u\le W_N\le NH+E_P(N)+O(dL)`$, proving the upper bound and giving $u/N\ll t$. At a prime the order is at least $N$ since the nonzero resultants with the polynomials $x^i-1$ for $1\le i\le N$ have absolute values at most $`2^d e^{NH}<p`$. The collision estimate gives a monic unit polynomial $G$ vanishing at the reading with

~~~math
     D=\deg G\ll X/\ell,\qquad H_G\ll t,\qquad
     u=NH_G+E_G(N)+o(X).
~~~

Indeed $N\exp(-c\sqrt{N/u})=o(X)$ for every fixed $c>0$, and replacing $N-D$ by $N$ shifts costs $O(DX/(N-D))$ in the excess by concavity. We have $P\mid G$ since the two fitting log volumes are $o(N)$, so at a prime coprimality would give log absolute resultant $o(N)$ by the shift index inequality whereas $p$ divides the resultant. The complex collision entropy at a root of $P$ is at most $`NH_G+E_G(N)+O(D)\le u+o(X)`$ by using the shifts of $G$. It therefore suffices to prove the lower bound at a complex root.

We can remove a maximal substitution $`P(x)=P_0(x^a)`$ before working at that root. The degree and $X$ divide by $a$, $H$ is unchanged, and $U$ can only decrease for $\alpha^a$. The entropy and shift excesses add over the residue classes modulo $a$ as in the cited transfer argument. The two rounded widths tend to infinity and the two excesses at them differ by $o(X/a)$ by concavity. Thus $`T,T_N`$ are preserved up to $o(1)$, and $\sigma$ is unchanged since only multiples of $a$ contribute. We allow a factor two at the width endpoints after rounding, which does not affect any estimate. Now take $G$ afresh at the complex root with the reduced parameters.

Apply the [small divisor conclusion following (2)](a-power-saving-in-the-degree-of-a-collision-polynomial.md#the-estimate) at $N$ with $X=Nt$. Indeed $`\ln(H_G/H_\parallel)\le U\le t^{-\delta}`$ if $C\delta>2$, even allowing rounding for large $U$. It supplies a divisor $F=PB$ of $G$ satisfying

~~~math
       d_F\ll t^\delta X/\ell=o(dZ),\quad H_B\ll t,\quad
        E_F(N)\le E_G(N)+D/2,\quad
        u\ge NH+E_F(N)-o(X).                                        \tag{3}
~~~

Here $L t^\delta/\ell\to0$ by $L\ll U$. We only need the one-sided comparison in (3).

## The cancellation estimate

Use the [separation of the two widths and the prime vector inequalities (5)–(7)](the-binary-count-across-an-interval-of-widths.md#separating-the-two-widths) for $F=PB$. We give the dependencies to include the endpoint $\ln(N/d)/L\to1$. Write $l=\deg B$. As in the proof of (4) there the signed sum estimate gives $`E_B(N)=O(X)`$ from (3) and $`E_P(N)=O(X)`$. The optimizing densities for $P,B$ at half width have mean errors $O(X/N)=o(1)$, and halving the width changes each excess by $o(X)$ since $`\ln(N/d_F)\to\infty`$. Thus for the short central vector $z$, the cofactor vector $y$ and the weighted sum of powered vectors $v$ defined there, we have

~~~math
 \begin{aligned}
 E_F(N)&\ge E_P(N)+d\|y\|^2/2+d\langle z,y\rangle-o(X),
 \\ \|z+bv\|^2&\le
       \left(\min(T_N,\sigma)-bc+
                b^2(cT/6+3c^3/32)+o(1)\right)ZL,
 \\ bd\langle y,v\rangle&\le (3bc^2/16)lL+o(X)=o(X)
 \end{aligned}
~~~

for fixed $b,c>0$. In the first line one keeps just the frequencies through $\lceil dZ\rceil$ in the nonnegative energy of the cofactor. For the last two lines the powered lists still use width $\lceil dZ^2 L^4\rceil$ and primes up to $cZ^2L$. The estimate for a shared powered factor uses $`E_P(2qN)=O(X)`$ by width comparison with $n$ since $2qN=O_c(n/L)$ here. There are at most $l/d=o(Z)$ omitted primes with a shared factor of degree $d$. The remaining mean error after summing over primes is $O(dZ X/N)=o(X)$, and all terms proportional to $lL$ are negligible by (3). No positive lower bound for $\ln(N/(dZ))/L$ is used in these lines.

On a subsequence with $`T\to T_0\ge1`$ choose $`c=4\sqrt{T_0}/3`$, $`b=2/(c\sqrt{T_0})`$. Complete the square with $z+bv$ in place of $z$. The last two estimates give

~~~math
     2E_F(N)\ge 2E_P(N)-
                  \left(\min(T_N,\sigma)-1/\sqrt T+o(1)\right)X .
~~~

Together with (3) this proves (1). The power of $U$ in the width condition is used to make the entire cofactor degree $o(dZ)$. A bound of this size at widths comparable to $X$ has not been established here.
