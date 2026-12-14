# One binary word for the linear gcd test in all degrees below a cutoff

Given a monic irreducible integer polynomial $P$ of degree $d$ and constant term $\pm1$, form
```math
 P_{256d}(Y)=\mathop{\mathrm{Res}}_T(P(T),Y-T^{256d})=\sum_j c_jY^j .
```
Retain $P$ if it is noncyclotomic and $\sum_j c_j^2\le 2^{124d}$. This is an integer test. It includes the degree-ten polynomial $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$.

For a length-$`n`$ binary word $U$, let $G_n(P,U)$ be the product of the following distinct primes. A prime $p>n^2$ must divide $|\mathrm{Res}(P,U)|$ exactly once, be prime to the discriminant of $P$, and have $\gcd(\bar P,\bar U)=T-x$ in $\mathbb F_p[T]$, with the multiplicative order of $x$ greater than $\max(n,p^{19/40})$. Take the empty product as one and set $G_n=1$ at zero resultant.

**Integer question.** Do there exist an integer $t\ge1$ and arbitrarily large $n$ at which a single binary word $U$ satisfies
```math
          G_n(P,U)^t\ge 2^n
     \qquad\text{for every retained }P\text{ with }d\le n^{9/10}\,?
```
A positive answer is equivalent to uniform exponential growth in the original cyclic subset-sum problem. The exponent linear in $n$ is open.

Unconditionally, almost every $U$ simultaneously satisfies $\ln G_n(P,U)\ge n\ln M(P)/3$ for every polynomial in this finite test at all sufficiently large widths. The fraction is $0.99$ in place of $1/3$ when $\ln M(P)\le0.01$. The bounds hold simultaneously after any changes to at most $n^{9/10}$ bits of $U$ and subtraction of any binary reference word on at most $n^{9/10}$ sites. Thus the passing word and all these perturbations can be chosen before knowing the degree or the polynomial. With probability one a single infinite sequence of fair bits has this property on every sufficiently long prefix.

## Which inputs the integer test retains

Write $H=\ln M(P)$. For the polynomial on the $`m`$th powers of the roots, Jensen's inequality and Parseval give $`M(P)^m\le\|P_m\|_2`$, where the norm is on coefficients. Also $`\|P_m\|_2\le\|P_m\|_1\le 2^d M(P)^m`$ by multiplying the linear factors. At $m=256d$ the test therefore retains every nontorsion unit with $H\le122\ln2/512$ and each retained polynomial has $H\le124\ln2/512<0.17$. This includes units of unbounded degree in the definition. The degree-ten example has $H<\ln(1.1763)<122\ln2/512$. [Degree-ten interval and exact example](one-linear-gcd-carries-almost-all-of-an-ordinary-word-norm-at-small-measure.md#a-numerical-example-under-the-fair-word-law)

There are at most $\exp(O(D\ln(2D)))$ retained polynomials of degree at most $D$. Indeed a root of any such polynomial has at most $(6b)^D e^{0.17b}$ ordinary endpoints on $b\ge D$ sites. Choose $b=\lceil C D\ln(2D)\rceil$ with a sufficiently large absolute $C$ so this number is smaller than $2^b$. A nonzero signed difference of length $b$ then vanishes at that root. There are at most $b3^b$ possible irreducible factors of all these differences together. This also gives a finite way to enumerate each test. [Finite endpoint volume bound](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff)

## One word across the entire finite test

The degree-uniform ideal sieve at $s=0.96$, $t'=0.0401$ bounds the number of nonzero attainable differences with $\ln G_n<\theta nH$ by $\exp((s+\theta t')nH+O(n^{0.98}\ln(2n)))$ for $d\le n^{9/10}$. The proof of the counting estimate uses only $H\le1$. It applies after subtracting any prescribed reference. At $H\le0.01$ the fair-word atom estimate gives exceptional probability at most $e^{-0.0001nH}$ for $\theta=0.99$. [Degree-uniform sieve and atom bound](a-linear-gcd-prime-for-ordinary-words-at-a-width-uniform-in-the-degree.md)

For $0<H\le0.17$ the fair-word maximum atom is at most $e^{-0.975nH}$. To verify the constant use the same progression bound with $g=4.9$ and take $r$ nearest to $1/(2H)$. Its relative deficit from $H$ is at most $\ln\Theta(gr e^{-2rH})/(rH)$ with $\Theta(u)=\sum_{j\in\mathbb Z}e^{-u j^2}$. Here $r\ge3$. At $r=3$ we have $rH\ge3/7$ and $gr e^{-2rH}\ge14.7e^{-1.02}>5.29$. At $r\ge4$ we have $rH\ge0.415$ and $gr e^{-2rH}\ge19.6e^{-1.17}>6$. Using $\ln\Theta(u)\le2e^{-u}/(1-e^{-3u})$ gives a deficit below $0.025$ in each case. Since $s+t'/3<0.974$, the exceptional probability for $\theta=1/3$, including zero difference, is at most $e^{-0.0005nH}$ uniformly at sufficiently large widths. The uniform degree bound $H\gg (\ln(2n))^{-3}$ absorbs the error in the sieve.

At $D=\lfloor n^{9/10}\rfloor$ the number of candidate polynomials, bit-change masks, and sparse references together is $\exp(O(n^{9/10}\ln(2n)))$. Each fixed change mask preserves the uniform distribution on $U$. A union bound, applying the small-height estimate where available, leaves exceptional probability at most $\exp(-c n/(\ln(2n))^3)$ at all sufficiently large $n$ for an absolute $c>0$. This summable estimate proves both the simultaneous and the infinite-prefix assertions.

If a uniform positive gap holds, the simultaneous lower bound supplies an integer $t$ working at every sufficiently large $n$. Conversely, for every fixed retained $P$ we have $\ln G_n(P,U)\le nH+d\ln n$ at every word, by the norm bound, including the convention at zero. Testing on any unbounded sequence of successful widths forces $H\ge (\ln2)/t$. Every discarded nontorsion polynomial already has $H>122\ln2/512$. These bounds give the uniform gap and hence the original cyclic growth statement. [Equivalence on the prescribed prime prefixes](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

```gp
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
d=poldegree(P); A=charpoly(Mod(x^(256*d),P),'y);
if(norml2(Vec(A))>2^(124*d),error("degree-ten integer test"));
p=20177; F=x^20-1-x-x^8;
g=gcd(P*Mod(1,p),F*Mod(1,p));
if(abs(polresultant(P,F))!=p || g/pollead(g)!=Mod(1,p)*(x-6859),error("linear gcd"));
if(znorder(Mod(6859,p))!=p-1,error("scalar order"));
```
