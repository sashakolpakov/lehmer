# An explicit trillion-coefficient prefix at an ordinary score threshold

Let $P$ range over the monic minimal polynomials of nontorsion algebraic units. Write $P^{[m]}$ for the monic polynomial whose roots are the $m$th powers of its roots, with multiplicity, and put $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$. At the single rational threshold $t=1001/1000$ one has
~~~math
           G_m\ \ge\ (1001/1000)^m\qquad(1\le m\le10^{12}).            \tag{1}
~~~
This includes the individual dyadic score $G_{2^{39}}$. No coefficient of any powered polynomial needs to be enumerated. The result concerns the ordinary threshold bits $\mathbf1_{G_m\ge t^m}$. The level-31 parity bits $(G_{64m^6}/1024)\bmod2$ involve a different comparison; (1) gives no new value of those bits. [Definition of the parity selector](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md)

## An effective first-omission bound

Let $0<\lambda\le1/100$. There is a unique $u>e$ with $(\ln u/u)^3=4\lambda$, since the left side decreases from $e^{-3}>4/100$ to zero on this interval. If $G_m<e^{\lambda m}$, then
~~~math
                      m>\frac{e\ln2}{3\lambda}\,u e^u .                \tag{2}
~~~
Indeed a winning polynomial has degree $d\ge2$ and log Mahler measure $H$. The inequalities $\|P^{[m]}\|_1\ge M(P^{[m]})=e^{mH}$ give $H<\lambda$ and $m>d\ln2/(\lambda-H)$. Voutier proves $H>2/(\ln(3d))^3$ and $H>(\ln\ln d/\ln d)^3/4$. The first excludes $d\le15$ here, since $\ln45<4$. Thus $\ln d\ge\ln16>e$, where the second lower bound is decreasing in $d$. Write $\ln d=u+s$ with $s>0$. Then
~~~math
 H>\lambda\left(\frac{\ln(u+s)}{\ln u}\right)^3(1+s/u)^{-3}
   \ge\lambda(1+s/u)^{-3}\ge\lambda(1-3s/u).
~~~
It follows that $m>(\ln2)u e^u(e^s/s)/(3\lambda)$. The minimum of $e^s/s$ on $s>0$ is $e$, proving (2). The factor $eu/3$ improves the bound $e^u\ln2/\lambda$ obtained by using only the degree cutoff. [Voutier, Theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3) · [Asymptotic lower bound using Louboutin's estimate](a-fixed-nonreal-mellin-value-for-the-first-drop-at-level-31.md#polynomial-growth-at-thresholds-approaching-one-would-suffice)

For (1) take $\lambda=\ln(1001/1000)<1/1000$. One has $u>183/10$. Indeed $\exp(1453/500)<183/10$ and $(9150/1453)^3<250$, so $(183/10)/\ln(183/10)<250^{1/3}<(4\lambda)^{-1/3}$. The function $y/\ln y$ is increasing for $y>e$. The rational exponential bounds needed here are
~~~math
 \sum_{k=0}^{20}\frac{x^k}{k!}
 +\frac{x^{21}}{21!(1-x/22)}<\frac{183}{10}\quad(x=1453/500),
 \qquad
 \sum_{k=0}^{40}\frac{(183/10)^k}{k!}>88{,}000{,}000.
~~~
The first expression majorizes $e^x$ by the geometric tail estimate. Also $e>27/10$ by its first six terms and $\ln2>2(1/3+1/81)>69/100$ by the arctanh series. Substitution in (2) gives the following strict lower bound for every omitted width:
~~~math
 \frac{(27/10)(69/100)(183/10)\,88{,}000{,}000}{3/1000}
                        =1{,}000{,}058{,}400{,}000 .
~~~

## Agreement at every level

For any integer $N\ge1$ form the Lambert series with summands $m q^m/(1-q^m)$ over $(m,N)=1$ for which $G_m\ge t^m$. At $t=1001/1000$ its positive-degree coefficients through $10^{12}$ agree with those of
~~~math
               -\frac1{24}\sum_{a\mid N}\mu(a)a E_2(az),
                 \qquad q=e^{2\pi iz}.
~~~
In fact each contributing Lambert index divides the coefficient index, so (1) suffices. The unrestricted identity follows by Möbius inversion on the primes dividing $N$. For $N>1$ the displayed form is holomorphic of weight two on $\Gamma_0(N)$, since $\sum_{a\mid N}\mu(a)=0$ and each $aE_2(az)-E_2(z)$ at $a>1$ is a holomorphic weight-two Eisenstein series at level $a$. For $N=1$ the formula gives the quasimodular benchmark $-E_2/24$. In particular the odd-index series has the stated prefix at level two and the prime-to-31 series has it at level 31. Agreement at every coefficient of the actual ordinary score series remains open. [Weight-two Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)

There is a uniform analytic consequence for the actual unrestricted scores. Give the selected series the benchmark's constant term and write $D=10^{12}$. Throughout the disk $|q|\le r<1$, the absolute difference between the two functions is at most
~~~math
          \frac{r^{D+1}(D+1-Dr)}{(1-r)^2(1-r^{D+1})}.
~~~
Indeed only missing indices above $D$ enter and $\sum_{m>D}mr^m=r^{D+1}(D+1-Dr)/(1-r)^2$. At every level this gives absolute error less than $10^{-237}$ throughout $\operatorname{Im}z\ge10^{-10}$. Evaluate the increasing tail bound at $r=e^{-s}$ for $s=2\pi\,10^{-10}$. Here $1-r\ge s/2>3\cdot10^{-10}$, $D+1-Dr\le1+Ds<701$, and $r^{D+1}< e^{-600}<10^{-260}$. The estimate leaves the behavior arbitrarily close to the real axis open.
