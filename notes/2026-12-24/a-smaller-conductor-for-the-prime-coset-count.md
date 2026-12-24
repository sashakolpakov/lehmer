# A smaller conductor for the prime coset count

## Degree-one primes for a cyclotomic extension and a radical

Let $`K_0`$ be a number field of degree $b$ containing a nontorsion algebraic unit $\beta$. Write $`D_0`$ for its absolute field discriminant. For an odd prime $r$ put

~~~math
 E=K_0(\zeta_r),\qquad F=E(\beta^{1/r}),\qquad
 B=\ln D_0+b\ln(br),\qquad X=2^n .
~~~

Here $`\zeta_r`$ is primitive. Allow the data to vary with $n$, subject to $rB=o(n)$. Then the number of **distinct rational primes** $X/2\lt p\lt X$ admitting a degree-one prime of $F$ is

~~~math
                \boxed{\displaystyle
                  \gg \frac{X e^{-2B}}{b r^2 n}
                    =\frac{X}{b r^2 n D_0^2(br)^{2b}} .}             \tag{1}
~~~

The implied constant is absolute. In particular for fixed $`K_0`$ and every odd prime $r\le\sqrt n$ there are at least $X/n^{b+3}$ such primes eventually, uniformly over the choice of $\beta$. The starting length here may depend on $`K_0`$. At each prime counted by (1) there is a reduction of $\beta$ having all $r$ distinct $r$-th roots in the prime field.

The key point is that the odd degree of $F/E$ forces any exceptional zero in the prime count to come from the zeta function of $E$. Its distance from one can then be estimated over the smaller field $`K_0`$.

## Two conductor bounds

For an abelian extension $L/K$ use [Thorner and Zaman's parameters (1.11) and (3.1)](https://arxiv.org/pdf/1803.02823#page=3),

~~~math
  Q(L/K)=\max_\chi \mathrm N_{K/\mathbb Q}\mathfrak f_\chi,\qquad
  \mathcal Q(L/K)=|\Delta_K| Q(L/K)[K:\mathbb Q]^{[K:\mathbb Q]} ,
~~~

where $`\mathfrak f_\chi`$ is the finite conductor of the Hecke character associated to $\chi$. We claim

~~~math
       \ln\mathcal Q(E/K_0)\le B,\qquad
       \ln\mathcal Q(F/E)\ll r B.                                   \tag{2}
~~~

For $`E/K_0`$ each conductor divides $`r\mathcal O_{K_0}`$. Indeed the extension is unramified away from $r$ at finite places. The Frobenius of an ideal away from $r$ acts on $`\zeta_r`$ by the absolute ideal norm modulo $r$, extending multiplicatively to fractional ideals. A totally positive generator congruent to one modulo $`r\mathcal O_{K_0}`$ at the primes above $r$ has norm congruent to one modulo $r$, by the determinant of multiplication over $`\mathbb Z_r`$. Thus the Artin map factors through the ray class group for this modulus with all real places included. This gives the conductor divisibility by [the ray class description of the conductor, Milne, Chapter V, §3](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=167). Hence $`Q(E/K_0)\le r^b`$.

Put $a=[E:\mathbb Q]\le b(r-1)$ and $s=[F:E]$. Since $E$ contains all $r$-th roots of unity, the Galois group of $F/E$ injects into them by taking the ratio of a conjugate of $\beta^{1/r}$ to itself. Thus $s=1$ or $r$. By the [conductor-discriminant formula (2.18)](https://arxiv.org/pdf/1803.02823#page=11) for $`E/K_0`$,

~~~math
                       \ln|\Delta_E|
                \le [E:K_0](\ln D_0+b\ln r)\le rB .
~~~

If $s=r$, the relative discriminant of $F/E$ divides the discriminant ideal $(r^r)$ of the integral power basis from $Z^r-\beta$, using the unit hypothesis. The $r-1$ nontrivial characters are powers of one another by exponents coprime to $r$. They have identical kernels, hence identical conductors. Applying the same formula gives $Q(F/E)^{r-1}\le r^{ra}$. If $s=1$ the conductor norm is one. Together with $a\ln a\le br\ln(br)$ this proves (2).

## The possible exceptional zero

Apply [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) to $F/E$, using the identity class and the whole group as the abelian subgroup. At $Y=X,X/2$ the number of unramified prime ideals of $E$ splitting completely in $F$, of norm at most $Y$, is

~~~math
           \frac{1+o(1)}s
              \left(\mathop{\mathrm{Li}}(Y)-\mathop{\mathrm{Li}}(Y^\rho)\right),             \tag{3}
~~~

omitting the second term if there is no exceptional zero. The relative errors tend to zero since $\ln\mathcal Q(F/E)=o(n)$ and $a=o(n)$.

If present, $\rho$ belongs to the $L$-function of a real character of $\mathop{\mathrm{Gal}}(F/E)$. The only such character is trivial, so $`\zeta_E(\rho)=0`$. Apply [Theorems 3.1 and 3.3 of the same paper](https://arxiv.org/pdf/1803.02823#page=11) now to **$`E/K_0`$**. Outside the near-one region of Theorem 3.1 we have $1-\rho\gg 1/B$ by (2), since $`\ln(\mathcal Q(E/K_0)3^b)\ll B`$. Inside it the zero comes from a real character of $`E/K_0`$ and Theorem 3.3 gives

~~~math
        (1-\rho)\ln\mathcal Q(E/K_0)
                           \gg \mathcal Q(E/K_0)^{-2}.
~~~

Here $b\ge2$ since $\beta$ is a nontorsion unit. In both cases $1-\rho\gg e^{-2B}/B$.

With a zero, $\rho>1/2$ and the main expression in parentheses in (3) at $X$ is

~~~math
            \int_\rho^1 X^v\,\frac{dv}{v}
                \gg X\min(1-\rho,1/\ln X)
                \gg X e^{-2B}/n .
~~~

At $X/2$ it is at most $2^{-\rho}$ times its value at $X$. Without a zero the analogous dyadic difference is asymptotic to $X/(2\ln X)$. Thus (3) gives $\gg X e^{-2B}/(sn)$ splitting prime ideals in the interval. At most $a\sqrt X$ have residue degree above one, negligible by $rB=o(n)$. Each remaining prime ideal extends to degree-one primes in $F$. Dividing by $a$ to count distinct rational primes proves (1), since $as\le br^2$. At such a prime $p\ne r$ the reduction of $`\zeta_r`$ retains order $r$, and $\beta$ is a unit, proving the root assertion.

## Application to the prime cosets

In the [coset minimum (6)](two-exceptions-in-a-coset-of-prime-order.md#the-minimum-over-cosets) take $`K_0=\mathbb Q(\sqrt\alpha)`$ and $\beta=\sqrt\alpha$, where $\alpha$ is the minimizing unit of degree $d$ and log measure $H$. This gives the same $E,F$ since $r$ is odd. Here $b\le2d$, $`\ln D_0=O(d\ln(2d))`$ by the power-basis discriminant bound for $\sqrt\alpha$ of log measure at most $H$, and $rd=O(\sqrt n)$. Thus $B=O(d\ln n)$ and (1) gives the following stronger lower bound in place of [the prime count (7)](two-exceptions-in-a-coset-of-prime-order.md#finding-enough-primes-with-the-full-coset),

~~~math
                  X\exp(-O(d\ln n)).
~~~

The squares of the $r$ roots of the reduction of $\beta$ are precisely the $r$ roots of the reduction of $\alpha$.

In particular the same minimum estimate holds even if one discards up to $X\exp(-(\ln n)^3)$ rational primes in advance and requires the order of the reduction of $\alpha$ to exceed $\sqrt p\exp(-(\ln n)^3)$. Indeed $d=O(\ln n)$ there. With $Y=\sqrt X\exp(-(\ln n)^3)$ the product of $\alpha^i-1$ for $1\le i\le Y$ is nonzero and has log absolute norm in $\mathbb Q(\alpha)$ at most $dY\ln 2+HY(Y+1)/2$. The number of excluded primes is at most this divided by $\ln(X/2)$, negligible compared with the improved count. The [simultaneous distance estimate](two-exceptions-in-a-coset-of-prime-order.md#simultaneously-bounding-all-the-distances) then applies unchanged.
