# Which roots of unity occur as Chebyshev traces of signed binary collisions?

Define $C_0=2$, $C_1=T$ and $C_{m+1}=TC_m-C_{m-1}$. A signed word is a nonzero polynomial with coefficients in $`\{-1,0,1\}`$. If $y\ne0$ is a root of a signed word and $m\ge2$, then $C_m(y)$ is a root of unity **if and only if** $y=\pm1$ and $3\nmid m$. Also $C_m(y)\ne0$. On a density-one set of primes this forces nearly full binary growth at every finite-field multiplier outside $`\{0,1,-1\}`$ whose transformed multiplier has polylogarithmic order.

For every $l\ge3$ and $m\ge1$, the polynomial $\Phi_l(C_m(T))$ is irreducible over $\mathbb Q$, where $\Phi_l$ is the $`l`$th cyclotomic polynomial.

## Irreducibility over the cyclotomic field

Fix a nonreal root of unity $\zeta$ of order $l$, write $K=\mathbb Q(\zeta)$, choose $v$ with $v+v^{-1}=\zeta$, and put $E=K(v)$. Both $v$ and $v^{-1}$ are algebraic integers. At every embedding, $\big||v|-|v|^{-1}\big|\le1$. Thus $|\ln|v||\le a$ with $a=\ln\varphi=\mathrm{arsinh}(1/2)$ and $\varphi=(1+\sqrt5)/2$.

We show that $v\notin E^q$ for every prime $q$. Suppose $w^q=v$ with $w\in E$. Then $w$ is an algebraic unit and $|\ln|\sigma w||\le a/q$ at every embedding. Since $K$ is abelian over $\mathbb Q$, every embedding of $K$ commutes with complex conjugation. For $t\in\mathcal O_K$ with $`|\mathrm{Im}\,\sigma t|<1/2`$ for every $\sigma$, the algebraic integer $t-\bar t$ has all conjugates of modulus below one. Its rational norm is zero, so $t$ is totally real. If all $`|\mathrm{Re}\,\sigma t|<1/2`$, the same argument with $t+\bar t$ gives $\bar t=-t$.

If $E=K$, the conjugates of $w\bar w$ lie between $e^{-2a/q}$ and $e^{2a/q}$. Since $e^{2a/q}\le\varphi<2$, their distances from one are strictly below one. The integer norm of $w\bar w-1$ gives $w\bar w=1$. This would make $v+v^{-1}$ real.

Otherwise $E/K$ is quadratic and its involution sends $v$ to $v^{-1}$. Put $r=N_{E/K}(w)$, so $r^q=1$. For odd $q$, replace $w$ by $r^{(q-1)/2}w$ to make its norm one while preserving its $`q`$th power. If $N_{E/K}(w)=1$, including the corresponding case at $q=2$, then $t=w+w^{-1}$ lies in $\mathcal O_K$. Each conjugate satisfies

```math
 |\mathrm{Im}\,\sigma t|\le 2\sinh(a/q)\le2\sinh(a/2)
       =\sqrt{\sqrt5-2}\lt1/2 .
```

This follows by extending $\sigma$ to $E$ and writing $\sigma w=\rho e^{i\theta}$. Hence $t$ is real and $\zeta=C_q(t)$ is real. When $q=2$ and $N_{E/K}(w)=-1$, use $t=w-w^{-1}\in\mathcal O_K$ instead. Then $`|\mathrm{Re}\,\sigma t|\le2\sinh(a/2)<1/2`$, so $t$ is purely imaginary and $\zeta=t^2+2$ is real. Each case contradicts the choice of $\zeta$.

Apply the same square obstruction to $-v$, whose trace is the nonreal root of unity $-\zeta$ and whose fields $K,E$ are the same. Consequently $v\notin-4E^4$, since $v=-4h^4$ would give $-v=(2h^2)^2$. The binomial irreducibility criterion gives $X^m-v$ irreducible over $E$ for every $m\ge2$. Its hypotheses require $v\notin E^q$ for each prime $q\mid m$ and, when $4\mid m$, also $v\notin-4E^4$. [Lang, *Algebra*, chapter VI, §9, Theorem 9.1, pp. 297–298](https://web.math.utk.edu/~finotti/s12/m552/Lang-Algebra-V-VI.pdf#page=77)

Choose $b$ with $b^m=v$ and put $y=b+b^{-1}$. Define $A_0=0$, $A_1=1$ and $A_{j+1}=TA_j-A_{j-1}$. Then $b^m=A_m(y)b-A_{m-1}(y)$ and

```math
                A_m(y)=\frac{v-v^{-1}}{b-b^{-1}}\ne0 .
```

Indeed $v=\pm1$ or $b=\pm1$ would make $\zeta$ real. Thus $E(y)=E(b)$ has degree $m$ over $E$. Since $C_m(T)-\zeta$ has degree $m$ and vanishes at $y$, it is irreducible over $E$, hence over $K$. Finally $\zeta=C_m(y)$ gives $K\subseteq\mathbb Q(y)$ and $[\mathbb Q(y):\mathbb Q]=m\phi(l)$. The monic polynomial $\Phi_l(C_m(T))$ has exactly that degree. The case $m=1$ follows directly.

## Excluding a signed collision

After removing an initial monomial from a signed word, its two extreme coefficients are $\pm1$. Its nonzero roots are units and all their conjugates $u$ satisfy $1/2<|u|<2$, by comparing the highest term with the sum of the smaller ones for $|u|\ge2$ and then reversing the word.

For even $m$, irreducibility gives the exact absolute rational norm of any root $y$ of $C_m(T)-\zeta$ as $|\Phi_l(2(-1)^{m/2})|$. Indeed $C_m(0)=2(-1)^{m/2}$. Each primitive conjugate of $\zeta$ is nonreal, so its distance from either $2$ or $-2$ is strictly larger than one. This norm excludes a unit.

For odd $m\ge3$ use $C_m(2\sin u)=2(-1)^{(m-1)/2}\sin(mu)$. A root of $C_m(T)-\zeta$ is

```math
 t=2\sin\!\left(\frac1m\arcsin\!\left((-1)^{(m-1)/2}\zeta/2\right)\right),
 \qquad |t|\le 2\sinh\bigl(\pi/(6m)\bigr)\lt1/2 .
```

The power series for the principal arcsine has nonnegative coefficients, so the inner modulus is at most $\arcsin(1/2)=\pi/6$ before division by $m$. The absolute sine series is bounded by the hyperbolic sine, and $\pi/18<1/5$ with $\sinh(1/5)\le5/24$. By irreducibility this root is a conjugate of every candidate. The signed annulus excludes it.

If $C_m(y)=0$ or $\pm1$, write $y=b+b^{-1}$. Then $b^m$ has order four, three or six, so $b$ is a root of unity and $y$ is totally real. For a nonzero totally real signed root, $t=y-y^{-1}$ is integral and every conjugate satisfies $|t|<3/2$. The norm of $t(t^2-1)(t^2-2)$ is zero. To see this, set $s=t^2$ at each embedding. For $0\le s\le1$ the absolute value is at most $4/(3\sqrt3)$, from the maximum of $\sqrt{s}(1-s)$. For $1\le s\le2$ it is at most $\sqrt2/4$. For $2\le s\le9/4$ it is at most $15/32$.

If $t^2=2$, then $y^2=2\pm\sqrt3$. The field $\mathbb Q(y)$ contains $y-y^{-1}=\pm\sqrt2$ and thus strictly contains $\mathbb Q(y^2)=\mathbb Q(\sqrt3)$. Writing a putative signed word as its even part plus $y$ times its odd part forces both parts to vanish at $y^2$. The conjugate $2+\sqrt3>2$ makes either nonzero part impossible. The remaining possibilities $t=0,\pm1$ give $y=\pm1,\pm\varphi,\pm\varphi^{-1}$. At a golden value the corresponding $b$ has order five or ten (the traces are $2\cos(j\pi/5)$ for $1\le j\le4$), whose powers never have order three, four or six. At $y=\pm1$, $b$ has order three or six and its $`m`$th power has order three or six exactly when $3\nmid m$. Both $1$ and $-1$ are roots of signed words. This proves the classification, including the zero target.

## Small order after reduction

Fix $A>0$ and write $n=\lfloor\log_2p\rfloor$. Let $K(x)$ be the inverse collision probability of $\sum_{j=0}^{n-1}\epsilon_jx^j$ for independent fair binary digits in $\mathbb F_p$. On a set of primes of relative natural density one, simultaneously for all $`x\notin\{0,1,-1\}`$ and all $2\le m\le n^A$, one has

```math
  C_m(x)=0\quad\text{or}\quad \mathrm{ord}(C_m(x))\le n^A
       \qquad\Longrightarrow\qquad K(x)\gg_A p/n^{4A+2}.
```

For a nonzero signed difference word $W$ of degree below $n$, remove all factors $T,T-1,T+1$ and normalize its leading sign, leaving a monic $W_0$. Compare $W_0$ with $G=C_m^q-1$ for $1\le q\le n^A$, and also with $G=C_m$ for the zero target. The classification gives $\mathrm{Res}(W_0,G)\ne0$. At a qualifying modular collision the prime divides this resultant. Each complex root $u$ of $W_0$ has $|u|<2$. Writing $u=b+b^{-1}$ gives $\max(|b|,|b|^{-1})\le1+\sqrt2$, hence $|C_m(u)|\le2(1+\sqrt2)^m$. The product formula therefore bounds the log absolute resultant by $O(n^{2A+1})$, including the zero target.

On a dyad $X<p\le2X$ there are at most two widths $n$. For each width average over the full probability distribution of the two words, giving the identical-word case separately probability $2^{-n}$. Each nonzero difference charges $O(n^{2A+1}/\ln X)$ primes per test. Summing over $O_A(n^{2A})$ tests and dividing by the number of dyadic primes gives mean total charge $O_A(n^{4A+1}/X)$. This charge bounds the excess collision probability simultaneously for all eligible $x$, since every such collision implies divisibility. Markov's inequality at $n^{4A+2}/X$ removes a fraction $O_A(1/n)$ of primes on each dyad. Adding $2^{-n}\le2/p$ and summing the exceptional counts over dyads proves the claim. Cauchy–Schwarz gives the same lower bound for the number of distinct binary sums.
