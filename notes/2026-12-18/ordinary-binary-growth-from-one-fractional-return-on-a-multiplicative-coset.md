# Ordinary binary growth from one fractional return on a multiplicative coset

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Put $`S=\{\sum_{j<n}u_jx^j:u_j\in\{0,1\}\}`$, using positions $0\le j<n$, and $g=(\ln|S|)/n$.

Fix positive constants $C,\eta$. Suppose $F\in\mathbb Z[T]$ is nonzero, has degree $m\le Cn$ and Mahler measure $M(F)\le e^C$. Assume every root of $F$ that is an algebraic unit is a root of unity. In particular $F=2W-1$ for any integer polynomial $W$ satisfies the root condition, since $1/2$ cannot be an algebraic integer. Suppose $k\mid p-1$, $m/k\le C$, and the reduction of $F$ vanishes at least $\eta k$ times on the coset $x\mu_k(\mathbb F_p)$, counting distinct elements. Then for every sufficiently large $p$,

~~~math
                     |S|\ge e^{c(C,\eta)n}
~~~

for some $c(C,\eta)>0$. Equivalently the coset count is the degree of $\gcd(F\bmod p,T^k-x^k)$. For $F=2W-1$, all these multipliers send the same word to $1/2$. The bound counts the ordinary binary sums at the specified $x$, including when $F(x)\ne0$. The coefficient norm of $F$ can grow with $n$.

## An exact norm inequality

Let $P$ be any monic irreducible nontorsion unit polynomial over the integers of degree $d$, with $P(x)=0\bmod p$. Write $H=\ln M(P)$ and $R=\deg\gcd(F\bmod p,T^k-x^k)$. With the preceding root condition alone, one has

~~~math
       \frac Rk\ln p\ \le\ mH+d\left(\ln M(F)+\frac mk\ln2\right).       \tag{1}
~~~

Take a complex primitive $`k`$th root $\zeta$, and let $J(T)=\prod_{i=0}^{k-1}F(\zeta^iT)$. Each factor resultant $`\mathop{\mathrm{Res}}(P,F(\zeta^iT))`$ is nonzero, because every $\zeta^i\alpha$ with $P(\alpha)=0$ is a nontorsion algebraic unit. The product of the resultants is the nonzero integer $`\mathop{\mathrm{Res}}(P,J)`$, since $J$ has integral coefficients by Galois invariance. As $k\mid p-1$, the $`k`$th roots lift bijectively from $\mathbb F_p$ to the $`k`$th roots in $\mathbb Z_p$ by Hensel's lemma. Embed $\mathbb Q(\zeta)$ in $\mathbb Q_p$ using any primitive lift. Exactly $R$ of the rotated polynomials have $x$ as a root modulo $p$. Each corresponding resultant lies in $p\mathbb Z_p$, and every other resultant is $p$-adically integral. Thus $p^R$ divides the product as an ordinary integer.

If $a$ is the leading coefficient of $F$ and $\rho_1,\ldots,\rho_m$ its complex roots with multiplicity, then, up to sign,

~~~math
 J(T)=a^k\prod_{j=1}^m (T^k-\rho_j^k).
~~~

Each factor evaluated at $\alpha$ has magnitude at most $2\max(1,|\alpha|)^k\max(1,|\rho_j|)^k$. Multiplying over both root lists gives $`|\mathop{\mathrm{Res}}(P,J)|\le 2^{dm}e^{kmH}M(F)^{kd}`$. This proves (1), including if the leading coefficient of $F$ vanishes modulo $p$.

There is also a directly computable replacement for the parenthesis in (1). Set $D_k(U)=a^k\prod_j(U-\rho_j^k)$ and let $\lVert D_k\rVert_1$ be the sum of its absolute coefficients. Evaluating $J(T)=\pm D_k(T^k)$ gives

~~~math
              \frac Rk\ln p\le mH+\frac dk\ln\lVert D_k\rVert_1.
~~~

Thus the exponential conclusion holds with the two assumptions on $M(F)$ and $m/k$ replaced by $\ln\lVert D_k\rVert_1\le Ck$. For $k$ a power of two the successive polynomials are the ordinary Graeffe root-squarings, with the leading coefficient squared on each step. This version uses the actual coefficient sum after root powering.

If the claimed growth bound failed, there would be an eligible sequence $p\to\infty$ with $g\to0$. The all-prime inverse supplies a $P$ as above with $H=O(g)$ and $d/n=O(g/\ln(1/g))$. Divide (1) by $n$. Its left side is at least $\eta(\ln2-o(1))$ and its right side tends to zero. [Simultaneous degree and measure bound, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## What one half hit gives at every prime

Fix $C>0$ and $\gamma>0$. A single polynomial $F=2W-1$ with $F(x)=0\bmod p$, degree at most $Cn$ and coefficient Euclidean norm $\lVert F\rVert_2\le n^{\gamma+o(1)}$ already gives

~~~math
       \liminf_{n\to\infty}g\,\frac{\ln n}{\ln\ln n}\ \ge\ \frac{\ln2}{\gamma}.             \tag{2}
~~~

In particular, if $bS=\mathbb F_p$ for $b\le n^{\kappa+o(1)}$ and fixed $\kappa\ge0$, the right side is $\ln2/(\kappa+1/2)$. Indeed one may represent $1/2$ with $n$ digits in $[0,b]$ and take $F=2W-1$. For a representation using at most $n^{\sigma+o(1)}$ nonzero digits the denominator improves to $\kappa+\sigma/2$, when positive.

To prove (2), restrict to a subsequence along which $g\ln n/\ln\ln n$ has finite limit $L$. Take the same inverse polynomial and set $N=\lceil\max(1,C)n\rceil$. The inverse gives $H=o(1)$ and $d\ln n/n\le L+o(1)$ since $v=\ln(1/g)\ge (1-o(1))\ln\ln n$ and $d(v-\ln v-O(1))/n\le g+O(g^3)$. The algebraic integer obstruction gives $`\mathop{\mathrm{Res}}(P,F)\ne0`$, and the common modular root implies $`p\mid\mathop{\mathrm{Res}}(P,F)`$. The coefficient square-norm estimate gives

~~~math
    \ln p\le NH+d\left(\ln\lVert F\rVert_2+\tfrac12\ln(N/d)+O(\ln\ln(3d))\right).
~~~

Here $d\ln(N/d)=o(n)$ because $d/n\to0$, and $d\ln\ln(3d)=o(n)$ by $d=O(n/\ln n)$. Dividing by $n$ gives $\ln2\le\gamma L$, as required. [Coefficient square-norm estimate, equation (3)](../2026-12-16/bounded-coefficient-resultants-on-the-logarithmic-degree-range.md#a-coefficient-square-norm-bound-at-every-degree)

Scalar coverage ensures a word for the single half hit in (2). Obtaining a word with bounded Mahler measure that hits a fixed fraction of a coset of comparable size is an additional condition. Whether scalar coverage at a polynomial cap suffices for an absolute positive binary growth rate remains open.
