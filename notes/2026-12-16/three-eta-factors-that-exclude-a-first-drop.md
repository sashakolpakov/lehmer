# Three eta factors that exclude a first drop

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, $d=\deg P$, and $M(P)$ its Mahler measure. For any three positive integers $a_1,a_2,a_3$, put $A=a_1+a_2+a_3$ and

~~~math
 F(T)=\prod_{i=1}^3(1-T^{a_i}),\qquad
 r=\deg\gcd(\bar P,\bar F)\quad\text{over }\mathbb F_2 .
~~~

The gcd counts multiplicities. The following estimate holds simultaneously for all degrees and all three exponents.

~~~math
 136 A\log M(P)\ \ge\ 69 r\log 2-\frac{3d}{2}\log(18\,000\,000).       \tag{1}
~~~

* If $r=d$ and $A\le1.031d$, then $M(P)>1.1763$.
* If $r\ge0.99d$ and $A\le d$, then $M(P)>1.1780$.

Either condition excludes $P$ as a winner at the first strict loss of the degree-ten benchmark on the grid $64,128,256,\ldots$. That benchmark has measure below $1.1763$, and each winner at such a loss has strictly smaller measure. The exponents may overlap or be even. [First-drop comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

## How the modular product enters

For $q=e^{2\pi iz}$ with $\operatorname{Im}z>0$, the polynomial used in the test is exactly the Euler factor of a weight-$3/2$ eta product,

~~~math
 q^{A/24}\prod_{n\ge1}F(q^n)
    =\eta(a_1z)\eta(a_2z)\eta(a_3z).
~~~

The rational exponent at infinity gives the sum $A$. No bound on the least common multiple of the three exponents enters (1). If $r=d$, then $\bar P$ divides the local factor at every index by substitution, so this comparison is available before the minimum is taken. For a proper divisor (1) uses only the common residual factor. [Dedekind eta product, Yang, p. 1](https://ir.lib.nycu.edu.tw/bitstream/11536/26403/1/000224115200011.pdf)

There is also a precise sense in which a fixed reciprocal source is close to a modular form. Put $E_j(q)=\prod_{n\ge1}\prod_{P(\alpha)=0}(1-\alpha^{2^j}q^n)$. Replace the roots of $\bar P$ with their unique odd-order root-of-unity lifts $\omega$, retaining multiplicities, and call the resulting series $E_\omega(q)=\prod_{n\ge1}\prod_\omega(1-\omega q^n)$. Then $E_j\equiv E_\omega\pmod{2^{j+1}}$ simultaneously in every Fourier coefficient. Reciprocity pairs the nontrivial lifts as $\omega,\omega^{-1}$. After multiplying by $q^{d/24}$, a pair gives a nonzero constant times a Siegel function of torsion characteristic, and each lift equal to one gives a Dedekind eta factor. Thus a fixed modular product, with a multiplier, gives increasing arithmetic precision for each source. [Proof of the dyadic coefficient congruence](the-graeffe-minimum-on-one-elliptic-curve.md#a-torsion-specialization-at-every-binary-precision) · [Siegel functions, product expansions and modularity](https://www.numdam.org/article/CM_1983__49_1_121_0.pdf#page=5)

Over the complex numbers each $E_j$ for a nontorsion source has a sequence of zeros tending to the cusp zero. Choose a root $\alpha$ with $|\alpha|>1$, put $b=\alpha^{-2^j}$ and take $z_n=(\arg b-i\log|b|)/(2\pi n)$. Then $e^{2\pi i n z_n}=b$, and $\operatorname{Im}(-1/z_n)\to\infty$. A nonzero modular form meromorphic at that cusp has a leading nonzero term in its local expansion and cannot have these zeros. Multiplying by any fixed power of $q$ preserves them. This shows precisely why the coefficient congruences give different information from a complex transformation law for the source.

If $\bar P$ is squarefree, the approximation gains **exactly one binary digit at each doubling** starting at width two. For a series write $v_2$ for the minimum valuation of its coefficients. Then

~~~math
        v_2(E_j-E_\omega)=v_2(E_1-E_\omega)+j-1\qquad(j\ge1).
~~~

Indeed the residual roots lift by Hensel's lemma to distinct units $\alpha_i$ in an unramified splitting field. Pair each with its torsion lift $\omega_i$. For $m=2^j$, the minimum coefficient valuation of the difference of the two monic power polynomials equals $\min_i v_2(\alpha_i^m-\omega_i^m)$. The lower bound follows by expansion, and evaluating the powered polynomial at $\omega_i^m$ gives the upper bound since all other factors are units. Frobenius permutes the $\omega_i$, and reversal gives the same coefficient valuation for the constant-term-one polynomials. Each $u_i=\alpha_i/\omega_i$ belongs to $1+2\mathcal O$, so $u_i^2\in1+4\mathcal O$, and $v_2(u_i^{2m}-1)=1+v_2(u_i^m-1)$ for even $m$. These valuations are finite because the source is nontorsion. Finally the map $A(T)\mapsto\prod_{n\ge1} A(q^n)$ preserves the minimum coefficient valuation of a difference when both constant terms are one. After dividing out the common power of two, the first nonzero discrepancy modulo two survives at the same index in the $n=1$ factor, and discrepancies from all $n>1$ begin later. This proves the claimed precision at every width.

For example, take distinct large odd primes $a,b,c$ of comparable size and any such $P$ with $\bar P=(1-T^a)(1-T^b)(1-T^c)/(1-T)$ in $\mathbb F_2[T]$. Here $d=A-1$ is even. The estimate excludes every such candidate for $d\ge33$. Covering the same polynomial by two untwisted binomials would require one of their exponents to be divisible by two of $a,b,c$. Indeed a primitive root of each of those three orders occurs in $\bar P$. The sum of the two exponents would then grow at least quadratically in the smallest prime.

Hakimoğlu-Brown gives a general auxiliary-polynomial inequality for divisibility by products of binomials and explicit bounds for one and two binomials. The common auxiliary discussed there for three binomials gives the constant $0.1284\ldots$ multiplying $d/A$ in the log-measure bound. The auxiliary below gives $0.1674142\ldots$ for $r=d$, and (1) quantifies how much incomplete divisibility it permits. [Hakimoğlu-Brown, Proposition 2.3 and remark after Theorem 3.1](https://www.academia.edu/178873363/Mahler_measure_bounds_from_binomial_congruences)

## An auxiliary polynomial and the resultant

Set $u=X^2$, and let $\Phi_j$ denote the $j$th cyclotomic polynomial. Use

~~~math
 W(X)=(1-u)^{24}(1+u)^{14}(1+u^2)^6(1+u^4)
             \Phi_3(u)^4\Phi_5(u)\Phi_6(u).
~~~

It has degree $136$ and all its roots are roots of unity. In the product $\prod_i W(T^{a_i})$, split each $1-X^2$ into $(1-X)(1+X)$. This gives $2\cdot24+14+6+1=69$ factors of the form $\prod_i(1\pm T^{2^j a_i})$. Each reduces to $\bar F^{2^j}$ in characteristic two. For each factor $V$, multiplication by $V$ on $\mathbb Z[T]/P$ has nullity $\deg\gcd(\bar V,\bar P)\ge r$ after reduction modulo two. This nullity formula follows by dividing $\bar P$ and $\bar V$ by their gcd. The integral determinant is therefore divisible by $2^r$ by Smith normal form. Each remaining cyclotomic factor has a nonzero integral resultant. Multiplicativity yields

~~~math
  2^{69r}\ \le\
  \left|\operatorname{Res}\left(P,\prod_i W(T^{a_i})\right)\right|
  \ \le\ \|W\|_\infty^{3d} M(P)^{136A},
  \qquad \|W\|_\infty=\max_{|z|=1}|W(z)|.
~~~

The upper bound uses the maximum modulus principle on $W$ and its reverse to bound $|W(z)|$ by $\|W\|_\infty\max(1,|z|)^{136}$. The resultants are nonzero since the roots of $P$ are nontorsion. The bound $\|W\|_\infty^2<18\,000\,000$ proved below gives (1).

In particular at $r=d$ the coefficient of $d/A$ in $\log M(P)$ is at least $c=(69\log 2-(3/2)\log(18\,000\,000))/136$. The exact comparison $2^{138000}10000^{280432}>18000000^{3000}11763^{280432}$ gives $\exp(c/1.031)>1.1763$. At $r/d\ge99/100$, the corresponding comparison is $2^{13662}10000^{27200}>18000000^{300}11780^{27200}$, giving the second claim.

One can keep every residual contribution. Put $r_j=\deg\gcd(\bar P,\bar F^{2^j})$ and $s_k=\deg\gcd(\bar P,\prod_i\bar\Phi_k(T^{2a_i}))$ for $k=3,5$. In (1), $69r$ may be replaced by

~~~math
           48r_0+14r_1+6r_2+r_3+5s_3+s_5 .
~~~

The two factors of $1-X^2$ both contribute $r_0$ per copy. The next three binomials contribute $r_1,r_2,r_3$ with their displayed powers. The last three cyclotomic factors contribute $4s_3,s_5,s_3$, because $\Phi_6$ reduces to $\Phi_3$ at two. This refinement includes roots outside the three original binomials.

## A certificate for the circle maximum

For $|X|=1$ set $t=u+u^{-1}\in[-2,2]$. Direct multiplication gives

~~~math
 S(t)=|W(X)|^2=(2-t)^{24}(2+t)^{14}t^{12}(t^2-2)^2
                   (1+t)^8(t^2+t-1)^2(t-1)^2 .
~~~

Write $f_i$ for the seven displayed bases, in order. Away from their zeros, the polynomial $(\prod_i f_i)S'/S$ is

~~~math
 -68t^8-80t^7+356t^6+330t^5-650t^4-384t^3+476t^2+104t-96 .
~~~

Its endpoint signs are opposite in each interval $[j/1000,(j+1)/1000]$ in the table. Degree eight accounts for all its zeros. On each interval every $f_i$ is monotone. Bounding $|f_i|$ by the larger of its two endpoint magnitudes and multiplying their indicated powers gives the upper bounds below, rounded up to thousands. All entries follow by substitution of rational endpoints.

| Left numerator $j$ | Upper bound for $S$, in thousands |
| ---: | ---: |
| $-1728$ | 17861 |
| $-1524$ | 10401 |
| $-1307$ | 5736 |
| $-588$ | 15898 |
| $489$ | 1969 |
| $825$ | 17065 |
| $1158$ | 10923 |
| $1495$ | 61 |

At either endpoint of $[-2,2]$ and at every zero of a base, $S=0$. This proves the circle bound. The unrestricted first drop remains open because the reductions of possible winners need not admit these three exponents with the required degree and gcd.

## Binomials with roots of unity as coefficients

The same constant applies to three rotated factors. Let $\xi_1,\xi_2,\xi_3$ be roots of unity of odd order in a cyclotomic field $K$ of odd conductor. Set $F_{\xi}(T)=\prod_i(1-\xi_iT^{a_i})$. At each prime ideal $\mathfrak p$ over two let $r_{\mathfrak p}$ be the degree of its residual gcd with $P$, and let $f_{\mathfrak p}$ be the residue degree. Then (1) holds with

~~~math
 r=\frac{1}{[K:\mathbb Q]}\sum_{\mathfrak p\mid2} f_{\mathfrak p}r_{\mathfrak p}.
~~~

Use $\prod_i W(\xi_iT^{a_i})$ in the same resultant. Each of its 69 indicated factors reduces to a power of $F_\xi$ at $\mathfrak p$. Its determinant valuation is at least $r_{\mathfrak p}$ over the local discrete valuation ring. Taking the absolute field norm collects all these divisibilities. Under every complex embedding of $K$ the coefficients $\xi_i$ still have modulus one, so precisely the same archimedean bound holds at each embedding. Division by $[K:\mathbb Q]$ gives the formula. Since two is unramified, the weights sum to one. If two is inert in $K$, a single residual gcd suffices.
