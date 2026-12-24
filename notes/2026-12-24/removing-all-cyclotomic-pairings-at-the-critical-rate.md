# Removing all cyclotomic pairings at the critical rate

## Resultants and the short optimizer

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit of degree $d\to\infty$. Write $`H_F=\ln M(F)`$ for log Mahler measure and $`E_F(v)`$ for the log Euclidean volume of the first $v$ coefficient shifts of $F$ less $`vH_F`$. For a fixed $`0<\epsilon<1`$ set

~~~math
       J=\ln d,\qquad \ell=\ln J,\qquad Z=J/\ell,\qquad X=dJ/2,
                        \qquad H_P\le J^{1-\epsilon}Z^{-3}.
~~~

Let $G$ be any monic integral unit polynomial with

~~~math
     n\asymp X,\qquad D=\deg G=o(X),\qquad
                        H_G=o(1),\qquad E_G(n)=o(X).                 \tag{1}
~~~

Use the [circle formulas (2)](the-full-gram-excess-at-half-the-prime-weight.md#a-positive-density-with-small-energy), with kernel $`V(t)=-\ln|2\sin\pi t|`$ on $\mathbb R/\mathbb Z$, pairing $`\mathcal B(y,z)=\int(V*y)\,dz`$ and squared seminorm $`\|z\|^2=\mathcal B(z,z)`$. The measure $`\mu_F`$ is the sum of the folded Poisson measures of the roots, using point masses on the boundary and retaining multiplicities. At shift width $w=\lceil d Z/2\rceil$ let $\xi$ optimize for $P$, so

~~~math
     0\le\xi\le d+w,\qquad \int\xi=d,\qquad
     V*(\mu_P-\xi)=h_P-\delta_P,\qquad h_P\ge0,\quad\int h_P=\delta_P .
~~~

**Theorem.** For the full cyclotomic part $C$ of $G$, or any monic divisor of it,

~~~math
 \boxed{\displaystyle
     \ln|\mathop{\mathrm{Res}}(C,P)|+\int h_P\,d\mu_C
       =(\deg C)(H_P+\delta_P)-\mathcal B(\mu_C,\xi)=o(X).}          \tag{2}
~~~

Both terms on the left are nonnegative. In particular the pairing is $o(X)$ since $`\delta_P=O(1)`$ below. The equality holds exactly because a point on the circle paired with the folded root measure of $P$ has potential $`H_P-\ln|P|`$ at that point. The potential formula for $`h_P`$ uses its continuous representative away from the boundary roots of $P$. No hypothesis that $P$ divides $G$ is needed in (2).

Now suppose $P\mid G$ and $`H_P\sim 9/(4Z^3)`$. Write $G=PNC$ with $C$ its full cyclotomic part. Then

~~~math
     \boxed{\displaystyle
            \mathcal B(\mu_N,\xi)=-(2+o(1))X,\qquad
                 E_N(v)\ge (1-o(1))X\quad(v/(d+D)\to\infty).}       \tag{3}
~~~

This removes both coprimality assumptions from the [earlier cofactor estimate (7)](the-full-gram-excess-at-half-the-prime-weight.md#removing-the-cyclotomic-factors-from-this-obstruction). It shows that some additional nontorsion factor is necessary in a slow binary reading at this width. It leaves open whether such factors can supply the cancellation.

## Reducing the rotations

The [interval estimate used for (6)](the-full-gram-excess-at-half-the-prime-weight.md#what-a-slow-binary-reading-would-require) and the Vandermonde bound give

~~~math
          \|\xi\|^2\ll X,\qquad
          w\delta_P\ll\|\xi\|^2/\ln(w/d)\ll X/\ell,
                           \qquad \delta_P\ll1 .                     \tag{4}
~~~

Write $P(T)=U(T^r)$ with $r$ maximal and $b=\deg U=d/r$. Then $U$ is irreducible and $`H_U=H_P`$. We first control the prime divisors of orders of torsion quotients of its roots. By the [relative height estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate), the largest abelian subfield of $\mathbb Q(\beta)$ for a root $\beta$ of $U$ has degree $O(J^{1-\epsilon})$. Indeed the lower-bound function there is $\gg Z^{-3}$ at all degrees through $dJ$ by eventual monotonicity. By [the field argument following (6)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-period-of-the-degree-losses), absence of substitutions implies that $\mathbb Q(\beta)/\mathbb Q(\beta^m)$ is Galois for every $m$. Thus the ratio of any two conjugates with the same $`m`$th power lies, after conjugation, in the group of roots of unity of $\mathbb Q(\beta)$. Every prime dividing its order is $O(J^{1-\epsilon})$, since a primitive $`p`$th root generates an abelian field of degree $p-1$.

Write $`T_r`$ for pushforward under multiplication by $r$ in turns. The optimizer $\xi$ has period $1/r$ by uniqueness and the rotational invariance of the problem. Put

~~~math
           \eta=T_r\xi/r,\qquad \Gamma_F=T_r\mu_F/r .
~~~

Here $`\Gamma_F`$ is the folded root measure of $F^{[r]}$ divided by $r$, where $F^{[r]}$ is the polynomial on $`r`$th powers, with multiplicities. It has mass $(\deg F)/r$, and $`H_{F^{[r]}}/r=H_F`$. The identity $\xi(t)=r\eta(rt)$ and the sine product give

~~~math
 \begin{gathered}
        \mathcal B(\mu_F,\xi)=r\mathcal B(\Gamma_F,\eta),
       \quad \|\eta\|^2=\|\xi\|^2/r\ll bJ,\qquad
       0\le\eta\le B=(d+w)/r,\quad\int\eta=b,
       \\ V*(\mu_U-\eta)\ge-\delta_P .
 \end{gathered}                                                       \tag{5}
~~~

In fact $`V*\xi(t)=(V*\eta)(rt)`$ and $`\Gamma_P=\mu_U`$. It suffices to prove $`\mathcal B(\Gamma_C,\eta)=o(bJ)`$.

## Disjoint tests

Suppose $y$ is a nonnegative bounded density, and for a monic integral unit polynomial $A$ and positive integer $a$ we have $`V*(\mu_A/a-y)\ge-\delta_P`$ and $`H_A/a\le H_U`$. If $A$ is coprime to $F^{[r]}$ for a monic integer polynomial $F$ with unit constant term, then the [folded resultant inequality (7)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) gives

~~~math
  \mathcal B(\Gamma_F,y)
       \le \frac{\deg A}a H_F+\frac{\deg F}r(H_U+\delta_P).          \tag{6}
~~~

Indeed replace $y$ by $`\mu_A/a`$ at upper cost $`(\deg F)\delta_P/r`$ and discard the nonpositive contribution from the log resultant with a minus sign. In particular for a positive rational combination of cyclotomic lists the upper bound on its pairing with $\eta$ is its mass times $`H_U+\delta_P`$. This includes sublists chosen by primitive order **after** pushforward, since $C^{[r]}$ is again a product of cyclotomic polynomials. At mass at most $D/r$ this upper cost is $o(bJ)$ by (1) and (4).

Put $`a_0=1-\epsilon/4`$, $`a_1=1-\epsilon/8`$. Take the primes in $`[J^{a_0},J^{a_1}]`$. For each form $`A_q=U(T^q)`$ and the polynomial $`B_q`$ on all nonidentity $`q`$th root rotations of the roots of $U$. Both are monic integral by Galois invariance. Omit any prime where one of the two polynomials meets $G^{[r]}$. We show that all omissions have negligible total reciprocal weight.

* If $`A_q`$ meets $G^{[r]}$, some root $\gamma$ of $G$ has $\gamma^{rq}$ a root of $U$, so the absolute logarithmic height of $\gamma$ is $`H_U/(dq)`$. Its degree is at least a constant times $dq/J^{1-\epsilon}$ by the same relative height estimate, since $\deg\gamma\le D\le dJ$ eventually. Distinct primes give distinct heights.
* If $`B_q`$ meets $G^{[r]}$, some root $\gamma$ of $G$ has $\gamma^r=\zeta\beta$ with $\zeta$ of order $q$ and $U(\beta)=0$. Thus $\gamma$ has absolute logarithmic height $`H_U/d`$. Since $`q\ge J^{a_0}`$, $\mathbb Q(\beta^q)=\mathbb Q(\beta)$ by the bound on primes dividing the orders of torsion quotients. Hence $\mathbb Q(\gamma)$ contains $\beta$ and also $\zeta$. The relative height estimate applies since the log Mahler measure of $\gamma$ is at most $`H_G=o(1)`$. It is at least a constant times $(q-1)Z^{-3}$, so again $\deg\gamma\gg dq/J^{1-\epsilon}$. Different primes here also require different irreducible factors. Indeed a common factor would make the same $\gamma$ work for both primes by Galois invariance of the lists, producing a torsion quotient of roots of $U$ of order equal to the product of the two large primes.

There are thus $`O(D J^{1-\epsilon}/(dJ^{a_0}))=o(J^{2-\epsilon-a_0})`$ omissions. Since $`2-\epsilon-2a_0<0`$, these have negligible total reciprocal weight. Denote the remaining set by $\mathcal Q$. By partial summation and the prime number theorem,

~~~math
              L=\sum_{q\in\mathcal Q}\frac1q\longrightarrow\ln(a_1/a_0)>0.
~~~

## Two tests for each prime

For each retained prime take two tests of cap at most $JB$,

~~~math
     y_q(t)=q\eta(qt),\qquad
     z_q(t)=\frac1{q-1}\sum_{i=1}^{q-1}\eta(t-i/q).
~~~

For $`y_q`$ the polynomial in (6) is $`A_q`$ with $a=1$, and for $`z_q`$ it is $`B_q`$ with $a=q-1$. Indeed $`V*y_q(t)=(V*\eta)(qt)`$ and the corresponding identity holds for the root measures by the sine product. Thus the potential error is at most $`\delta_P`$ for $`y_q`$. For $`z_q`$ average the rotations of (5).

Write $`\langle v_q\rangle=L^{-1}\sum_{q\in\mathcal Q}v_q/q`$. Then

~~~math
    \|\langle y_q\rangle\|^2+\|\langle z_q\rangle\|^2\ll bJ .
                                                                         \tag{7}
~~~

For $`z_q`$ this follows from convexity and invariance under rotation. For $`y_q`$ the diagonal contribution is $`\|\eta\|^2/L`$ by Fourier expansion. At distinct primes $q,p$, the polynomials $`A_q,A_p`$ are disjoint by height. Replacing each density by its root measure at the stated potential cost and applying the folded resultant inequality gives

~~~math
      \mathcal B(y_q,y_p)
          \le b(p+q)H_U+b(p+q)\delta_P\ll bJ .
~~~

This proves (7).

Let $v$ be either average in (7). We claim

~~~math
            \mathcal B(\Gamma_G,v)\ge -o(bJ),\qquad
            \mathcal B(\Gamma_{G/C},v)\le o(bJ).                     \tag{8}
~~~

For the first, let $u$ optimize for $G$ at shift width $n$. By (1) and the circle formulas its energy is $o(X)$ and the potential error has the form $h-\delta$ with $h\ge0$ and $\int h=\delta=o(1)$. Thus $`T_r u/r`$ has energy at most $`\|u\|^2/r=o(bJ)`$ by Fourier expansion. The potential difference from $`\Gamma_G`$ is an average of $h-\delta$ over $r$ preimages and is bounded below by $-\delta$ for $`V*(\Gamma_G-T_r u/r)`$. Thus (7) and Cauchy–Schwarz give the first claim, since $v$ is nonnegative with mass at most $`bJ^{a_1}`$. The cap of $v$ would be too high for a two-sided estimate.

For the second claim apply (6). The height terms are uniformly $o(bJ)$ as $`\deg A/a\le bJ^{a_1}`$, $`H_G=o(1)`$ and $D/r=o(bJ)$. This proves (8). In particular both averaged tests pair with $`\Gamma_C`$ to at least $-o(bJ)$.

## Recovering all orders

For each $q$ split $`\Gamma_C=C_{0,q}+C_{1,q}`$ by whether the primitive order is coprime to $q$ or divisible by it. The identity

~~~math
    \mathcal B(\Gamma_C,y_q)=\mathcal B(T_q\Gamma_C,\eta)
~~~

shows that the coprime orders appear unchanged since $`T_q`$ permutes their primitive roots. The remaining list is cyclotomic and contributes at most $o(bJ)$ by the upper estimate following (6), since its mass is at most $D/r$. Thus

~~~math
           \mathcal B(\Gamma_C,y_q)
                    \le\mathcal B(C_{0,q},\eta)+o(bJ).
~~~

Likewise, moving the rotations of $`z_q`$ onto $`\Gamma_C`$ gives a cyclotomic list divided by $r(q-1)$. Each primitive root of order divisible by $q$ occurs at least $q-2$ times per original copy. Indeed for a reduced fraction of denominator $m$ divisible by $q$, adding $i/q$ leaves the numerator coprime to all primes dividing $m$ except possibly $q$, and at most one $i$ loses coprimality there. The remaining list is again Galois invariant and contributes at most $o(bJ)$. Hence

~~~math
           \mathcal B(\Gamma_C,z_q)
                   \le \frac{q-2}{q-1}\mathcal B(C_{1,q},\eta)+o(bJ).
~~~

All these errors are uniform. Put $`W_j(q)=(H_U+\delta_P)\int d C_{j,q}-\mathcal B(C_{j,q},\eta)\ge0`$ for $j=0,1$. Since $`D(H_U+\delta_P)/r=o(bJ)`$, the two displays and (8) imply

~~~math
          \left\langle W_0(q)+\frac{q-2}{q-1}W_1(q)\right\rangle=o(bJ).
~~~

Both coefficients are at least $1/2$, and $`W_0(q)+W_1(q)`$ is independent of $q$. This proves (2) by (5).

In particular, for $`H_P\ll Z^{-3}`$ one has
$`\ln|\mathop{\mathrm{Res}}(C,P^{[k]})|=o(X)`$
uniformly over $1\le k\le J^{1-\tau}$ preserving degree at the marked root, for any fixed $`0<\tau<1`$. Indeed apply (2) to the irreducible $P^{[k]}$, with log measure $`kH_P`$, and $\epsilon=\tau/2$.

Under the extra hypotheses of (3), the [pairing for the whole cofactor (6)](the-full-gram-excess-at-half-the-prime-weight.md#what-a-slow-binary-reading-would-require) is $`\mathcal B(\mu_{NC},\xi)=-(2+o(1))X`$. Subtract (2) to get the first conclusion of (3). For the second, if $`E_N(v)\le X`$, its optimizer has potential error $O(X/v)$ and squared seminorm at most $`2E_N(v)+o(X)`$. Pair it with $\xi$, of squared seminorm $(2+o(1))X$ by that same calculation. Replacing the optimizer by $`\mu_N`$ can reduce the pairing by at most $O(dX/v)=o(X)$. Cauchy–Schwarz now forces $`E_N(v)\ge(1-o(1))X`$, as claimed.
