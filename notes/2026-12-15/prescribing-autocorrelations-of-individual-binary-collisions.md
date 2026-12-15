# Prescribing autocorrelations of individual binary collisions

Take $n$ elements of an abelian group and write $Y$ for their number of ordinary binary subset sums. Let $A$ be any largest fiber of the subset-sum map. For distinct words $u,v\in A$, form their missing mask $V=\sum_{u_i=v_i}X^i$ over $\mathbb F_2$, with positions $0\le i<n$. Its autocorrelation is $c(V)=V(X)V(X^{-1})$. The following bounds apply directly to consecutive powers in every prime cycle.

**One missing residue gives a positive support bound.** Let $q=2^m$, $m\ge1$, and take a binary root $\zeta$ of degree $2m$ satisfying $\zeta^q=\zeta^{-1}$. At least one such root exists at each $m$. If even one nonzero value in $\mathbb F_q$ never occurs as $c(V)(\zeta)$ for a distinct pair in $A$, then

~~~math
       Y\ge\frac{2^{\min(n,2m)}}{q(2\sqrt q+1)}
        \ge\frac13\,2^{\min(n,2m)-3m/2}.                                \tag{1}
~~~

Thus $m=\lfloor n/2\rfloor$ gives $Y\ge 2^{m/2}/3$ after a single missing-value test at any chosen such root. Conversely, on any sequence with $\log Y=o(n)$, choosing $m=\lfloor(2/3-\delta)n\rfloor$ for fixed $0<\delta<1/6$ allows **every** nonzero residue, each realized by one actual collision in every largest fiber. At prescribed distinct widths the same residue can be attained separately whenever (1) fails at each width. This specifies the complete autocorrelation modulo the minimal polynomial of $\zeta$. Equality of its Laurent polynomials across widths would require further information. [The three-width condition for full autocorrelations](what-the-missing-positions-in-three-binary-collisions-determine.md)

## The finite-field norm circle

Put $K=\mathbb F_{q^2}$, $S=\sum_{j<n}\zeta^j$, and project each binary word to its value at $\zeta$. The binary rank is $r=\min(n,2m)$ by the power basis. The image $B$ of $A$ therefore has size at least $|A|/2^{n-r}\ge 2^r/Y$. A primitive root of order $q+1$ has the asserted degree, since the order of two modulo $q+1$ divides $2m$ and no positive divisor at most $m$ can work. For two projected words $a,b$ the mask has value $S+a+b$, and

~~~math
               c(V)(\zeta)=\mathrm N_{K/\mathbb F_q}(S+a+b).
~~~

For $`t\ne0`$ the norm circle has $`q+1`$ points. Its sum against every nontrivial additive character of $`K`$ has absolute value at most $`2\sqrt q`$. To verify the reduction to the classical Weil bound, write $`\psi(s)=(-1)^{\mathrm{Tr}_{\mathbb F_q/\mathbb F_2}s}`$ and the character as $`z\mapsto\psi(\mathrm{Tr}_{K/\mathbb F_q}(hz))`$ with $`h\ne0`$. Replacing $`z`$ by $`hz`$ changes the norm target to $`v=t\mathrm N(h)`$. There is one element of trace zero and norm $`v`$. For trace $`w\ne0`$, the count is $`1-\psi(v/w^2)`$, since $`Z^2+wZ+v`$ has both its roots outside $`\mathbb F_q`$ precisely when $`\mathrm{Tr}_{\mathbb F_q/\mathbb F_2}(v/w^2)=1`$. The character sum is therefore

~~~math
               -\sum_{w\ne0}\psi(w+\sqrt v/w).
~~~

The Weil bound applies to this binary Kloosterman sum. Equivalently the negative of the displayed expression is the excess over $q+1$ in the point count of the nonsingular elliptic curve $y^2+xy=x^3+v$, so the Hasse bound suffices. [Kloosterman sums and elliptic curves in characteristic two](https://www.cecm.sfu.ca/~lisonek/C3.html)

Translation by $S$ preserves the absolute character bounds. Decomposing the indicator of $B$ into its constant part and its orthogonal complement in the additive Fourier basis bounds the number of ordered pairs $a,b\in B$ hitting $t$ from below by

~~~math
              \frac{q+1}{q^2}|B|^2-2\sqrt q\,|B|.
~~~

If $|B|>q(2\sqrt q+1)$ this exceeds $|B|$, the maximum contribution from equal projected words. Lifting a pair of distinct images gives two distinct words in the specified fiber, proving (1).

## Individual low lags without a modulus

Write $Q_s(V)=\sum_{i<n-s}V_i V_{i+s}$ in $\mathbb F_2$ for the coefficient at positive lag $s$. If a prescribed bit vector fails to occur as $(Q_1(V),\ldots,Q_k(V))$ in that largest fiber for $1\le k<n$, then

~~~math
                 Y\ge\frac1{2^{(3k-n)/2}+2^{k-n}}.                      \tag{2}
~~~

To prove this, choose $u,v$ independently and uniformly in $A$, temporarily allowing equality. For a nonzero binary linear combination $Q$ of the $k$ quadratics let $j$ be the largest active lag. Its polar matrix has rank at least $n-j$ because the rows numbered $0,\ldots,n-j-1$ and columns $j,\ldots,n-1$ form a lower triangular square matrix with diagonal one. Translating the mask by the all-ones word preserves this polar matrix.

Every normalized Walsh coefficient of $g(w)=(-1)^{Q(\mathbf1+w)}$ has magnitude at most $2^{-(n-k)/2}$. Squaring the coefficient and writing its two inputs as $w,w+h$ kills the inner mean unless $h$ lies in the radical of the polar form. The coefficient bound is also the operator norm bound for normalized convolution by $g$ on the binary cube. Apply it to the indicator of $A$, of density $\mu\ge1/Y$. Dividing the resulting quadratic form by $\mu^2$ bounds the absolute bias for the random pair by $Y2^{-(n-k)/2}$.

Fourier inversion on the $k$ output bits bounds each pattern probability from below by $2^{-k}(1-(2^k-1)Y2^{-(n-k)/2})$. The equal-word event costs only $1/|A|\le Y2^{-n}$. This proves (2). Parseval also bounds total variation from uniform for the pair law allowing equality by $Y2^{-(n-2k)/2}/2$. Thus if $\log Y=o(n)$ the collision law covers a proportion tending to one of the lag patterns for every $k\le(1/2-\delta)n$ with fixed $\delta>0$. When $k\le(1/3-\delta)n$, every pattern occurs. These are individual masks. The existence of a missing nonzero residue or lag pattern at every eligible multiplier remains unproved.
