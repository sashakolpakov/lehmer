# An all-prime binary subset bound through four septillion positions

Let $p$ be prime, let $x\in\mathbb F_p^\times$, and let $B_0,\ldots,B_{N-1}$ be independent fair bits. Let $Y_N(x)$ count the distinct values of $\sum_{i<N}B_i x^i$ in $\mathbb F_p$. Write $L_N(x)$ for minus the natural logarithm of the largest probability of a single value, and put $`m=\min(N,\lceil\log_2 p\rceil,\mathop{\mathrm{ord}}_p x)`$. For every positive integer $N$,

~~~math
\begin{aligned}
L_N(x)&>\frac{\min(m,4.10\cdot10^{24})}{2002},
\\ \log Y_N(x)&>\frac{\min(m,4.55\cdot10^{24})}{2002}.
\end{aligned} \tag{1}
~~~

These bounds raise the previous width limits of $9.5\cdot10^{22}$ and $1.9\cdot10^{23}$, respectively. The proof charges a putative small endpoint exponent for both the measure of its algebraic lift and the rank of its powers. It gives a further restriction on the discriminant of any failure just beyond these limits. [Previous bounds](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#consequence-for-ordinary-subset-sums-in-a-prime-cycle)

## Transferring the entire binary partition

Put $\eta=1/2002$. First consider $n\le m$ and $n\le2^{128}$. Write $E$ for either $L_n(x)$ or $\log Y_n(x)$ and assume $E\le\eta n$. Since $L_n(x)\le\log Y_n(x)$, also $L_n(x)\le\eta n$. One fair bit already rules this out for $n<256$. For the remaining widths, $p>2^{n-1}$.

Put $j=\lfloor L_n(x)/\log 2\rfloor$. Some two binary words on the first $j+1$ positions agree at $x$, as otherwise their largest atom would be smaller than the observed one even before convolving with the remaining bits. Remove the initial power of $T$ from their difference and choose the leading sign positive. The resulting monic signed polynomial has degree at most $j$ and constant term $\pm1$. Choose a monic irreducible factor $F$ vanishing at $x$ modulo $p$, and let $\alpha$ be a root. Its degree $d$ is at most $j$, and it is an algebraic unit.

A cyclotomic factor $\Phi_q$ would have $q\le2\varphi(q)^2\le2j^2\le2^{257}$. Also $q/\varphi(q)\le1+\log_2 q\le258$, by ordering the distinct prime factors and bounding the $i$-th from below by $i+1$. Thus $q\le258j<n$ and $x^q=1$, which the order hypothesis excludes. The bound $q\le 2\varphi(q)^2$ follows prime power by prime power, since $\varphi(\ell^a)^2/\ell^a\ge1$ except at $\ell^a=2$, where the ratio is $1/2$. [Short collision and cyclotomic-order estimates](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

Let $M$ be the Mahler measure of $F$, the product of $\max(1,|\gamma|)$ over its roots, and put $H=\log M$. The coefficient two-norm of the original signed polynomial gives $M\le\sqrt{j+1}\le2^{64}$. At width $\ell$ the resultant with any signed word difference coprime to $F$ has absolute value between $1$ and $\ell^d M^{\ell-1}$. If this upper bound is below $p$, divisibility by $p$ is impossible. Every binary equality modulo $p$ at that width then holds at $\alpha$ as well. The reverse implication follows by divisibility by $F$.

Here $d\log n\le 128n/2002<n(\log2)/4$. For $M\le\sqrt 2$ the bound at $\ell=n$ is less than $2^{3n/4}<p$. For $M>\sqrt 2$, choose $\ell=\lfloor n/128\rfloor$. Again $\ell^d M^{\ell-1}<2^{3n/4}<p$. The native atom estimate gives

~~~math
 L_n(x)\ge L_\ell(\alpha)\ge\frac{\ell}{2}(1-M^{-2})
             >\frac{\ell}{4}\ge\frac{n}{1024}>\eta n .
~~~

Thus $M\le\sqrt 2$ and the entire partition at width $n$ transfers. Applying the same atom estimate at $n$ gives

~~~math
                 H\le\tfrac12\log(1001/1000)<1/2000. \tag{2}
~~~

All subsequent estimates use the native sums at $\alpha$. They also hold directly, at arbitrary width, for any nontorsion algebraic unit whose native $E$ satisfies $E\le\eta n$. Indeed the first $\min(d,n)$ powers are independent over $\mathbb Q$, so $L_n\ge\min(d,n)\log2$, and the native atom estimate gives (2). [Finite native atom estimate](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

## The measure and the rank enter additively

Let $\mu$ be the native endpoint distribution and put $C_n=-\log\sum_y\mu(y)^2$. Cauchy–Schwarz gives $\log Y_n\ge C_n$. Use the native theta estimate with $r=1000$ and parameter $h=1$ for $L_n$, or $h=2$ for $C_n$. Write $\sigma^2=hr/4$, $z=\sigma e^{-rH}$ and $D_z=\sum_{k\in\mathbb Z}\exp(-k^2/(2z^2))$. In the formula for consecutive positions the rank contribution is $\min(d,n/r)=d$, since $d\le\eta n/\log2<n/r$. Hence

~~~math
 \frac{E}{n}\ \ge
 \ \frac1r\log\frac{D_\sigma}{D_z}+\frac{d}{n}\log D_z .
 \tag{3}
~~~

This inequality retains the degree of the original unit, including conjugates whose quotients are roots of unity. [Native theta estimate, equation (3)](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Poisson summation gives $D_z=\sqrt{2\pi}z(1+\delta_z)$, with $\delta_z=2\sum_{k\ge1}e^{-2\pi^2z^2 k^2}$. By (2), $z^2>250/\mathrm e>80$. Thus $\delta_z\le2/(e^{2\pi^2z^2}-1)<10^{-9}$. In particular $r^{-1}\log(D_\sigma/D_z)>H-10^{-9}$. Also

~~~math
 \log D_z>\tfrac12\log(h\,500\pi)-\tfrac12>b,
 \qquad b=\begin{cases}3.17& (h=1),\\3.52& (h=2).\end{cases}
~~~

Taking $\epsilon=10^{-9}$, the alleged failure must therefore satisfy

~~~math
                  H+b\,d/n-\epsilon\lt E/n\le\eta. \tag{4}
~~~

## The width forced by the powered discriminants

Group the conjugates of $\alpha$ according to whether their quotient is a root of unity. Galois transitivity makes the classes the same size $s$. The products within classes are conjugates of a unit $\beta$ of degree $d_0=d/s$ whose distinct conjugates have nontorsion quotients. Indeed each product is a representative to the power $s$ times a root of unity. The moduli agree within each class, so $\log M(\beta)=H$. The degree bound through $10^{19}$ and (2) imply $d_0>10^{19}$. [Class products and degree certificate](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#one-integer-certificate-for-the-degree-range)

For an exponent $j$ let $P_j$ be the minimal polynomial of $\beta^j$. Use $m_1=200$ and assign each prime $j$ at most $1237$ the weight in the first row entry whose upper endpoint is at least $j$. Zero weights are discarded.

| Upper endpoints in increasing order | Corresponding weights |
| --- | --- |
| $5,7,11,13,17,23,29,37,47,71,101,167,317$ | $0,1,2,3,4,5,6,7,8,9,10,11,12$ |
| $457,557,647,733,811,887,953,1033,1103,1171,1237$ | $11,10,9,8,7,6,5,4,3,2,1$ |

Over the retained indices write

~~~math
\begin{aligned}
 T&=\sum_j m_j=1760, & U&=\sum_j j m_j=705144,
 & V&=\sum_j m_j^2=54538, & v&=\frac{V}{2TU},
 \\ A&=\prod_{p>1}p^{2m_1m_p}
      \prod_j\prod_{i=0}^{m_j-1}(2i+1)
                   \left(i!\binom{2i}{i}\right)^2,
 \\ G&=\left(\prod_j|\mathop{\mathrm{disc}}P_j|^{m_j^2}\right)^{1/(d_0V)} .
\end{aligned}
~~~

The confluent determinant inequality gives

~~~math
            H\ge v\left(\frac{\log A}{V}+\log\frac{G}{d_0T}\right).
            \tag{5}
~~~

Every $\beta^j$ has degree $d_0$ and generates the same field $K$ as $\beta$. Thus $\mathbb Z[\beta^j]\subseteq\mathbb Z[\beta]\subseteq\mathcal O_K$ are orders of the same rank. The discriminant multiplies by the square of the index, giving $`G\ge|\mathop{\mathrm{disc}}P_1|^{1/d_0}\ge|\mathop{\mathrm{disc}}K|^{1/d_0}>22`$. The last bound holds throughout $d_0>10^{19}$. [Confluent determinant proof](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-determinant-with-multiplicities-on-prime-powers-of-the-slope) · [Root-discriminant bound](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#one-integer-certificate-for-the-degree-range)

Put $w=bd/(vn)>0$. Substituting (5) in (4) and using $n=bsd_0/(vw)$ gives

~~~math
 n>N_b\,\frac{G}{22}\,s\,\frac{e^{w-1}}{w},\qquad
 N_b=\frac{22\,e\, b\, A^{1/V}}{vT}
               \exp\!\left(-\frac{\eta+\epsilon}{v}\right). \tag{6}
~~~

The factor $e^{w-1}/w$ has minimum one. Exact integer comparisons give $N_{3.17}>4\cdot10^{24}$ and $N_{3.52}>44\cdot10^{23}$. For each claimed width $B$ the certificate bounds $\log[A(22b/(BvT))^V]$ from below by a bit-length difference times a rational lower bound for $\log2$. This gives a strictly positive lower bound for $\log(N_b/B)$. Applying the result at $n=\min(m,B)$ gives those two finite bounds because convolution with the remaining bits decreases the largest atom weakly and preserves or increases the support. [Exact certificate for both limits](verify_power_discriminant_subset_width.py)

For the next window $N_b<n\le2N_b$, (6) forces $s=1$ and $G<44$ at any failure, and hence $`|\mathop{\mathrm{disc}}P_1|^{1/d_0}<44`$. This applies to native sums at every width in the window and to prime sums under the transfer hypotheses above.

## What the next window requires of the conjugates

Let $F$ be any subfield of $K$ of degree $f>10^{18}$, and let $t$ be the fraction of its embeddings that are real. The relative discriminant formula gives $`G\ge|\mathop{\mathrm{disc}}K|^{1/d_0}\ge|\mathop{\mathrm{disc}}F|^{1/f}`$. Odlyzko's unconditional table, row $75$, therefore gives

~~~math
 G>60.704^t\,22.353^{1-t}\exp(-200.01/f)
   >60.7^t\,22.35^{1-t}.
~~~

For the last inequality use $e^{-u}\ge1-u$ and multiply each base by $1-200.01/10^{18}$. Already $F=K$ yields $G>22.35$. The exact certificate gives $\log(N_b/B)>0.009$ for the first width $B=4\cdot10^{24}$ and $\log(N_b/B)>0.018$ for the second width $B=4.4\cdot10^{24}$. Using $e^u>1+u$ with the certified rational margins gives $(22.35/22)N_{3.17}>4.10\cdot10^{24}$ and $(22.35/22)N_{3.52}>4.55\cdot10^{24}$. Truncation as above proves (1). [Odlyzko, unconditional discriminant bounds, Table 4](https://www-users.cse.umn.edu/~odlyzko/unpublished/discr.bound.table4)

By (2) the unit $\beta$ is reciprocal, since a nonreciprocal algebraic integer has measure at least the real root of $X^3-X-1$, which exceeds $1.3$. [Smyth’s nonreciprocal bound, equation (15)](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

Take $F=\mathbb Q(\beta+\beta^{-1})$. The conjugation sending $\beta$ to $\beta^{-1}$ fixes $F$ and the quadratic equation of $\beta$ over $F$ gives $f=d_0/2$. Each embedding of $F$ corresponds to an inverse pair of conjugates of $\beta$. Their sum is real precisely when the pair is real or lies on the unit circle. Thus $t$ is the fraction of conjugates of $\beta$ that are real or have modulus one. Since $6070^{17}2235^8>4400^{25}$, the condition $G<44$ forces $t<17/25$. In particular every failure in the next window has more than $8d_0/25$ nonreal conjugates off the unit circle. A Salem unit has $t=1$ and any failure with this $\beta$ requires $n>(60.7/22)N_b$ by (6). The unrestricted width tail remains open.

The same integer certificate gives a separate polynomial-degree bound. Every nontorsion algebraic unit of degree at most $10{,}233{,}881{,}290{,}511{,}792{,}007$ has $H>1/2000$. With the lower bound $G>22$, the last integer degree for which this profile certifies the inequality is $D=10{,}061{,}914{,}032{,}501{,}761{,}895$. The script encloses the logarithms in (5) at $D$ and $D+1$ by rational intervals. For stable degree at least $10^{12}$, the bound $3.108-8.6d_0^{-2/3}$ on the logarithmic root discriminant gives $G>2797/125$. The cutoff scales linearly with $G$ in (5), yielding the stated $\lfloor D(2797/125)/22\rfloor$. Smaller stable degrees are covered by the earlier $10^{19}$ bound, and taking the product within torsion classes preserves $H$ while decreasing or preserving the degree. This certifies a finite initial interval of degrees. [Root discriminant estimate, Lemma 4](https://arxiv.org/pdf/1211.3110#page=7) · [Integer and rational interval checks](verify_power_discriminant_subset_width.py)

## How far the prime multiplicities can extend the cutoff

Fix a target $H>h$ with $h>0$ and use a constant lower bound $G>R>0$ in (5). Allow any positive integer weight $m_1$ and any finitely supported list of nonnegative integer prime weights $m_p$. For these weights the degree cutoff obtained from (5) is $D_m(h)=R A^{1/V}e^{-h/v}/T$. Put $c_p=\max(0,\log p-hp)$. Then

~~~math
                 D_m(h)\le 2R\exp\!\left(\sqrt{\sum_p c_p^2}\right).
~~~

The sum is finite because $\log p/p\to0$. To prove the bound, consider a derivative block of weight $m\ge1$. For $0\le i<m$ the product $i!\binom{2i}{i}=(2i)!/i!$ has $i$ factors at most $2m$, and $2i+1\le2m$. Multiplying the resulting bounds $(2m)^{2i+1}$ gives $(2m)^{m^2}$ for the whole block. Thus all blocks together contribute at most $(2T)^V$ to $A$. Since $TU\ge m_1\sum_p p m_p$,

~~~math
 V\log\frac{D_m(h)}{2R}
 \le 2m_1\sum_p m_p c_p
 \le 2m_1\sqrt{\sum_p m_p^2}\sqrt{\sum_p c_p^2}
 \le V\sqrt{\sum_p c_p^2}.
~~~

In fact a search for any degree cutoff above $2R$ needs only the primes with $c_p>0$. For a prime with $c_p=0$ and $m_p>0$, delete its weight and denote the new data by primes. The loss $2h(TU-T'U')\ge 2h m_1 p m_p$ offsets the deleted Frobenius term $2m_1m_p\log p$. The deleted derivative block costs at most $m_p^2\log(2T)$, and $T'\le T$. It follows that

~~~math
 V\log(D_m(h)/R)\le V'\log(D_{m'}(h)/R)+m_p^2\log 2,
 \qquad V=V'+m_p^2 .
~~~

Thus deleting this prime preserves or improves any cutoff at least $2R$. At $h=1/2000$ all the relevant primes are below $20000$, since $e^{10}>(27/10)^{10}>20000$ and $\log x/x$ decreases there. The ceiling also applies to the width calculation. With $h=\eta+\epsilon$, the analogue of $N_b$ using $R$ equals $(eb/v)e^{-h/(2v)}D_m(h/2)$. As $v^{-1}e^{-h/(2v)}\le 2/(eh)$, varying the prime weights leaves this width bounded for every fixed $h$, $b$ and $R$.
