# How many generators can have a short power equal to one marked unit?

For an odd prime $p$ put $r=\mathop{\mathrm{ord}}_p(2)$ and $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. For $y$ generating $\langle2\rangle$, write $Y_a(y)$ for the number of binary subset sums of $1,y,\ldots,y^{a-1}$, and $E_a(y)$ for minus the logarithm of their largest probability under independent fair bits. Fix $B>0$ and consider primes with $r>B(\ln p)^2$.

* For **any nonnegative integer function $g(a)=o(\ln\ln a)$**, the lower limit of the $`(g(a)+1)`$st smallest value of $a^{-1}\ln Y_a(y)$ equals the infimum of the native limiting support rates over nontorsion algebraic units. The same conclusion holds independently for $a^{-1}E_a(y)$ and its native rate.
* For the near-maximal frequency fraction $F(p,y)$ defined in the preceding reduction, **any $g(a)=o(\ln\ln a/\ln\ln\ln a)$** gives the same admissible exponents $c>0$ for $F(p,y)\le e^{-ca}$ with $g(a)$ generator exceptions as for every eligible multiplier at every sufficiently large prime.

The proof counts the generators in the actual finite group that take a short power to one specified element. The realizing primes depend on the fixed input unit. The uniform positive growth exponent remains open. [Native rates, frequency fraction and full-class reduction](the-worst-binary-growth-among-generators-of-the-doubling-orbit.md)

## An exact count in a cyclic group

Let $x$ generate a cyclic group of order $r$, take $b\ge1$, let $s=\gcd(b,r)$, and take an integer $1\le T<r$. The number of generators $y$ with $y^v=x^b$ for some $1\le v\le T$ equals

~~~math
 \frac{\varphi(r)}{\varphi(r/s)}
       \sum_{e\mid r/s}\mu(e)\left\lfloor\frac{T}{se}\right\rfloor.       \tag{1}
~~~

Indeed, writing $y=x^u$ with $u$ a unit modulo $r$, we need $vu\equiv b\bmod r$. This is possible precisely when $\gcd(v,r)=s$. For such a $v$ it specifies one unit class modulo $r/s$, which has $\varphi(r)/\varphi(r/s)$ unit lifts modulo $r$. Since $u$ is invertible and $T<r$, a given $y$ occurs for at most one $v$. Möbius inversion counts the integers $v/s\le T/s$ coprime to $r/s$, giving (1).

Suppose $b\le T$ is squarefree, all its prime divisors are at most $C\ln(2b)$, and $b$ is large. Uniformly for $r>T$, (1) is at least

~~~math
       \min\left\{\varphi(b),\ c_C\frac{\ln T}{\ln\ln(3b)}\right\}.     \tag{2}
~~~

At $v=s$ the number of lifts is at least $\varphi(s)$ by the prime-power formula for $\varphi$. This gives the first bound when $s=b$. When $s>\sqrt T$ the same lifts give at least $\sqrt{s/2}>T^{1/4}/\sqrt2$ by $\varphi(s)^2\ge s/2$. In the remaining case choose a prime $k\mid b/s$. Squarefreeness gives $k\nmid r$. All $v=sk^j\le T$, $j\ge0$, contribute distinct generators. There are at least $\ln T/(2\ln k)$ such choices because $s\le\sqrt T$. These cases prove (2).

## Bounds on the realizing prime

Fix the minimal polynomial $P$ of a nontorsion algebraic unit $\alpha$, its degree $d$, and $H=\ln M(P)$. The preceding certificate supplies a fixed reduced progression $k\equiv1\bmod m_P$. For large $L$ take $b$ to be the product of the primes in this progression in $[L,2L]$. The prime number theorem in the fixed progression gives $\ln b\asymp_P L$. Since the sum of the reciprocals of these primes is $O(1/\ln L)$, we also have $\varphi(b)=(1-o_P(1))b$. The certificate for $Q(Z)=P(Z^b)$ applies since $b\equiv1\bmod m_P$ and the prime factors of $b$ exceed the finite list of power obstructions for $\alpha$.

For any sufficiently large $X\ge\exp(\exp(b))$ there is a prime and a generator satisfying

~~~math
   X\lt p\le \exp\!\big(\exp(X^{C_0})\big),\qquad
   \langle x\rangle=\langle2\rangle,\qquad P(x^b)=0\bmod p.             \tag{3}
~~~

Here $C_0$ can be taken fixed for $P$. To recall the quantitative step, the auxiliary prime of the certificate is at most $P(2^b)\le\exp(O_P(b))$. Take all primes up to $X$ as the excluded set. Linnik's theorem gives a reference prime $t_0$ in the certificate class with $X<t_0\le X^{O_P(1)}$. The modulus freezing the valuations at the excluded odd primes has logarithm at most $O(X\ln X)+\ln Q(2^{t_0})=X^{O_P(1)}$. A second application gives a prime $t$ in the frozen class, larger than $Q(2^{t_0})+Q(2)$ and at most $\exp(X^{O_P(1)})$. The certificate forces an odd prime $p>X$ dividing $Q(2^t)$ with $t\nmid p-1$. Taking $x=2^t$ gives (3). Along these primes $r/(\ln p)^2\to\infty$: the reduction $x^b$ of the **fixed** unit $\alpha$ and two generate the group of order $r$, so the fixed-source order argument applies as $b$ varies. [Prime extraction and order argument](the-worst-binary-growth-among-generators-of-the-doubling-orbit.md#allowing-a-growing-number-of-exceptional-generators)

## Binary rates and the frequency estimate

Fix $\epsilon>0$. Write $h_S,h_\infty$ for the native limiting rates of $\ln Y_m(\alpha)/m$ and $E_m(\alpha)/m$. Choose an integer $N=N(P,\epsilon)\ge2$ so both normalized quantities are within $\epsilon$ of their limits at all $m\ge N$. In (3) use $X=\exp(\exp(A b))$ for a fixed $A$ large enough that $a\ge2Nb$. Take $T=\lfloor a/N\rfloor$. Then $b\le T<r$, since $r\ge\log_2(p+1)$. Also $\ln\ln a\ll_{P,\epsilon} b$ by the upper bound in (3). Since $\ln\ln(3b)\ll\ln\ln a$ and $\varphi(b)\sim b$, (2) gives at least $c_{P,\epsilon}\ln\ln a$ distinct generators for large $b$.

For each such $y$ and its exponent $v$, divide the $a$ bits into their $v$ residue classes of positions modulo $v$. Each class evaluates, up to its scalar $y^j$, at $y^v=x^b$, a reduction of $\alpha$. Every native equality at $\alpha$ persists in that reduction. The joint number of outputs is therefore at most the product of the native support sizes for the classes. Choosing a most probable native output in each independent class puts at least the product of their probabilities into one modular output. All class lengths are $\lfloor a/v\rfloor$ or $\lceil a/v\rceil$, hence at least $N$. We obtain $\ln Y_a(y)/a\le h_S+\epsilon$ and $E_a(y)/a\le h_\infty+\epsilon$. This argument allows reducible $P(Z^v)$. Taking the infimum over fixed sources and then $\epsilon\downarrow0$ proves the required upper bounds for the order statistics. The unrestricted native-partition lower bound supplies the reverse inequalities. [Native partition at the binary width](the-binary-growth-exponent-at-prime-roots-of-two.md#counting-ordinary-subsets-at-the-same-primes)

For a frequency exponent $c$ failing in the full class, the preceding reduction supplies a fixed unit with $H<c$. Use $X=\exp(\exp(A b\ln(2b)))$ and $T=\lfloor\kappa a/\ln(2a)\rfloor$ with $\kappa>0$ fixed small in terms of $P,c$. Taking $A$ sufficiently large gives $b\le T$. Equation (3) now gives $\ln\ln a\ll_{P,c} b\ln(2b)$, hence $b\gg_{P,c}\ln\ln a/\ln\ln\ln a$. Equation (2) supplies at least a fixed positive multiple of this last quantity in distinct generators. For each $y$ choose a monic irreducible factor of $P(Z^v)$ vanishing at $y$ in $\mathbb F_p$. Its degree $d'$ is at most $dv$ and its log measure is at most $H$, since $M(P(Z^v))=M(P)$. The marked-unit ellipsoid bound gives

~~~math
 -\ln F(p,y)\ \le\ (a-1)H+
 d'\ln\!\left(\sqrt2\,\pi\sqrt{a d'}\right).
~~~

Choose $\kappa$ so that $d'\le a$ and the second term is less than $(c-H)a/2$ for large $a$. Then every counted generator violates the frequency estimate. Taking $g(a)$ of the stated smaller order proves the claim, including an attained endpoint of the admissible exponents. [Ellipsoid bound with its degree dependence](the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#a-lower-bound-from-any-marked-unit-polynomial)
