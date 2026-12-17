# The discounted subset count at any prescribed intermediate scale

At a prime $`p`$ let $`Y_j(x)`$ count the distinct subset sums of $`1,x,\ldots,x^{j-1}`$, with $`Y_0=1`$. Put $`m=\lceil\log_2p\rceil`$, $`r=3/4`$, and define

~~~math
  g_{p,x}=\frac{\ln Y_m(x)}m,\qquad
  Z_{p,x}=(1-r)\sum_{j\ge0}r^jY_j(x).
~~~

**Every-width theorem.** Fix any nontorsion algebraic unit $`\beta`$ of logarithmic Mahler measure $`H=\ln M(\beta)<\ln(4/3)`$. Write $`h=\lim_{j\to\infty}j^{-1}\ln Y_j(\beta)`$. For every prescribed function $`f(m)\to\infty`$ with $`f(m)=o(m)`$, and at every sufficiently large integer width $`m`$, a positive proportion of the primes $`2^{m-1}<p\le2^m`$ have a multiplier $`x`$ satisfying

~~~math
 \mathop{\mathrm{ord}}_p(x)>\sqrt p,\qquad
 g_{p,x}=h+o(1),\qquad
 |\ln Z_{p,x}-f(m)|\ll_\beta 1+\ln\ln\ln f(m).                \tag{1}
~~~

The proportion has a positive lower bound depending only on $`\beta`$. The onset can depend on $`f`$ and $`\beta`$. The displayed iterated logarithm is used only at sufficiently large arguments. All the marked partitions at width $`m`$ agree with the characteristic-zero partition at a single radical of $`\beta`$ chosen for that width.

For example fix any unbounded set of integer widths and take $`f(m)=\ln m`$. It suffices for a positive Mahler gap to find $`\delta>0`$ such that on a density-one set of primes, at all sufficiently large widths in this set, every multiplier of order above $`\sqrt p`$ satisfies $`g_{p,x}\ge\delta`$ whenever

~~~math
              |\ln Z_{p,x}-\ln m|\le\sqrt{\ln\ln\ln m}.
                                                                    \tag{2}
~~~

Indeed under gap failure one can fix a nontorsion unit with $`H<\min(\delta,\ln(4/3))`$ and $`h\le H`$. The error in (1) is $`O_\beta(1+\ln\ln\ln\ln m)`$ here, so all the constructed marks pass (2) eventually. A density-zero exceptional set of primes contributes $`o(2^m/m)`$ primes to each such interval. This proves the reduction. A uniform positive lower bound in (2) remains open. More generally any tolerance whose ratio to $`1+\ln\ln\ln f(m)`$ diverges works with the chosen scale $`f`$.

## The generating function in the radical degree

Let $`P`$ be the minimal polynomial of $`\beta`$, with degree $`d`$. For each $`b\ge1`$ form the free $`\mathbb Q(\beta)`$-algebra $`\mathbb Q(\beta)[T]/(T^b-\beta)`$ of dimension $`b`$ as a vector space, and let $`u_b`$ be the class of $`T`$. Whenever $`P(T^b)`$ is irreducible this is the field of a $`b`$th root of $`\beta`$. Grouping sites by exponent modulo $`b`$ gives, for $`0\le s<b`$,

~~~math
 Y_{kb+s}(u_b)=Y_k(\beta)^{b-s}Y_{k+1}(\beta)^s .              \tag{3}
~~~

Distinct choices of the $`b`$ coordinate values give distinct elements by the power basis. The submultiplicative support counts at $`\beta`$ have rate $`h\le H`$, by the fixed-field embedding box estimate $`Y_j(\beta)\ll_\beta (1+j)^d e^{jH}`$. [Power-basis decomposition](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md#the-contributions-of-the-residue-classes-of-exponents)

Put $`A_k=r^kY_k(\beta)`$, $`A=\max_{k\ge0}A_k`$, and $`\mathcal Z_b=(1-r)\sum_{j\ge0}r^jY_j(u_b)`$. Since $`h<-\ln r`$, the sequence $`A_k`$ decays exponentially, and $`A\ge A_1=2r>1`$. Equation (3) gives the exact meromorphic generating function

~~~math
 \sum_{b\ge1}\frac{\mathcal Z_b}{1-r}z^b
   =\sum_{k\ge0}
       \frac{zA_k}{(1-zA_k)(1-zA_{k+1})}.                     \tag{4}
~~~

For $`|z|<1/A`$, sum the geometric interpolations
$`\sum_{s=0}^{b-1}A_k^{b-s}A_{k+1}^s`$ over $`b`$. Absolute convergence permits summation over $`k`$. The right side continues meromorphically to the whole plane, since $`\sum A_k<\infty`$ and the possible poles $`1/A_k`$ have no finite accumulation point. All poles are positive real and have order at most two.

Let $`D`$ be the number of pairs $`k,k+1`$ with $`A_k=A_{k+1}=A`$. Define the positive constant $`B`$ by the two finite sums below.

~~~math
 B=\sum_{\substack{A_k=A\\A_{k+1}\lt A}}\frac1{1-A_{k+1}/A}
   +\sum_{\substack{A_k\lt A\\A_{k+1}=A}}\frac{A_k/A}{1-A_k/A}>0.
~~~

For some $`\rho_\beta<1`$, the coefficient asymptotic is

~~~math
 \mathcal Z_b=(1-r)A^b\bigl(bD+B+O_\beta(b\rho_\beta^b)\bigr). \tag{5}
~~~

Indeed an adjacent pair of maxima contributes $`b A^b`$. A pair with exactly one maximal endpoint gives the corresponding finite geometric sum, whose limiting coefficient is displayed in $`B`$. All lower values of $`A_k/A`$ are bounded by a fixed $`\rho_\beta<1`$, and $`\sum_k\max(A_k,A_{k+1})<\infty`$ bounds the remaining sum by $`O_\beta(b A^b\rho_\beta^{b-1})`$. At least one ordered pair leaves a maximum, which proves $`B>0`$. The pole at $`1/A`$ is simple when $`D=0`$ and double otherwise. In particular, for $`\delta_\beta=\mathbf1_{D>0}`$,

~~~math
                  \ln\mathcal Z_b=b\ln A+\delta_\beta\ln b+O_\beta(1).
                                                                    \tag{6}
~~~

## Choosing a radical degree close to the target

For any fixed $`0<\eta<1`$ and integer $`Q_0\ge2`$, every sufficiently large real $`v`$ admits an integer $`b`$ with

~~~math
 |b-v|\ll_{\eta,Q_0}1+\ln\ln\ln v,\qquad
 q>Q_0\ (q\mid b,\ q\text{ prime}),\qquad
 \sum_{q\mid b,\ q\ {\rm prime}}\frac1{q-1}<\eta .              \tag{7}
~~~

To prove this, choose a fixed $`Q\ge Q_0`$ large enough that $`\sum_{n>Q}1/[n(n-1)]<\eta/4`$, and let $`M`$ be the product of the primes through $`Q`$. Take the first $`L=\lceil C_\eta(1+\ln\ln\ln v)\rceil`$ integers above $`v`$ congruent to one modulo $`M`$, and put $`N=L\ln(2v)`$. No prime $`q\le Q`$ divides a candidate. Each $`Q<q\le N`$ divides at most $`L/q+1`$ candidates. Their average reciprocal-divisor sum is at most

~~~math
 \sum_{q>Q}\frac1{q(q-1)}
       +\frac1L\sum_{q\le N}\frac1{q-1}.
~~~

The second sum before division by $`L`$ is $`O(1+\ln\ln N)=O(1+\ln\ln\ln v)`$ by Mertens's estimate for reciprocal primes. For primes $`q>N`$, the product of the candidates is at most $`(2v)^L`$, so the number of prime-divisor occurrences above $`N`$, including repetitions across candidates, is at most $`L\ln(2v)/\ln N`$. Their average contribution is $`O(\ln(2v)/(N\ln N))=o(1)`$. Choosing $`C_\eta`$ large gives mean below $`\eta`$, proving (7). [Mertens's estimate](https://math.colgate.edu/~integers/y34/y34.pdf#page=5)

There are only finitely many primes $`q`$ for which $`\beta`$ is a $`q`$th power in $`K=\mathbb Q(\beta)`$. Any such root is a unit, and the nonzero image of $`\beta`$ in the finitely generated free group $`\mathcal O_K^\times/\mu(K)`$ is divisible by only finitely many primes. Choose $`Q_0`$ above those primes and two. Then every $`b`$ in (7) is odd, and the binomial irreducibility criterion makes $`T^b-\beta`$ irreducible over $`K`$. Thus $`P(T^b)`$ is irreducible over $`\mathbb Q`$ with degree $`bd`$. [Vahlen–Capelli criterion, Theorems 8.1 and 8.2](https://arxiv.org/pdf/0904.3057#page=27)

Apply (7) with $`v=(f(m)-\delta_\beta\ln f(m))/\ln A`$, and take $`\eta=1/(100d)`$. Then $`b\to\infty`$, $`b=o(m)`$ and (6) gives

~~~math
           |\ln\mathcal Z_b-f(m)|\ll_\beta 1+\ln\ln\ln f(m).
                                                                    \tag{8}
~~~

## Reductions at a positive proportion of primes at every width

Write $`X=2^{m-1}`$. The prime ideal theorem in the fixed field $`K`$ gives $`(1+o_\beta(1)) X/\ln X`$ prime ideals of norm in $`(X,2X]`$, and those of residue degree above one cost $`O_\beta(\sqrt X)`$. If the reduction $`y`$ of $`\beta`$ at a remaining ideal has order at most $`\sqrt p`$, that ideal divides $`\prod_{i\le\sqrt{2X}}(\beta^i-1)`$. Counting with log norms and using $`|N(\beta^i-1)|\le2^d e^{iH}`$ removes at most $`(H+o_\beta(1))X/\ln X`$ ideals.

Also remove all primes $`p\equiv1\bmod q`$ for any prime $`q\mid b`$. By Brun–Titchmarsh at $`2X`$, each congruence costs at most $`4X/((q-1)\ln(2X/q))`$ rational primes, hence at most $`d`$ times that many ideals. Since $`q\le b=o(m)`$, the total cost is at most $`(4d\eta+o(1))X/\ln X`$. As $`H<\ln(4/3)`$, a fixed positive fraction remains. Each rational prime underlies at most $`d`$ ideals. At every resulting mark $`\gcd(b,p-1)=1`$, so $`y`$ has a unique $`b`$th root $`x`$ in $`\mathbb F_p^\times`$, of the same order as $`y`$. [Prime ideal estimate](https://arxiv.org/pdf/1803.02823#page=2) · [Brun–Titchmarsh inequality, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks102309.pdf#page=30)

Let $`\alpha`$ be a root of $`T^b-\beta`$. The prime-field value $`x`$ is a root of its minimal polynomial $`P(T^b)`$. By (3) and $`m/b\to\infty`$, $`\ln Y_m(\alpha)=(h+o_\beta(1))m`$ along the chosen sequence. There are at most $`Y_m(\alpha)^2`$ distinct nonzero differences between the native endpoints. Each has absolute norm at most $`m^{bd}\exp((m-1)H)`$ since $`M(P(T^b))=M(P)`$. Each norm is therefore divisible by only $`O_\beta(\ln m)`$ primes in $`(X,2X]`$. Erasing all these primes costs at most

~~~math
              e^{(2h+o(1))m}O_\beta(\ln m)=o(X/\ln X),
~~~

since $`2h\le2H<2\ln(4/3)<\ln2`$. All surviving width-$`m`$ partitions agree. This proves the rate assertion in (1).

Finally set $`\lambda=(-\ln r-h)/2>0`$. There is a fixed $`C_\beta`$ such that $`\ln Y_k(\beta)\le(h+\lambda)k+C_\beta`$ at every $`k`$. By (3), $`r^jY_j(\alpha)\le\exp(-\lambda j+C_\beta b)`$ at every width $`j`$. The finite-field and native supports agree through $`m`$, and reduction is surjective on endpoints at every width. Hence

~~~math
   0\le\mathcal Z_b-Z_{p,x}\ll_\beta e^{-\lambda m+C_\beta b}
          \ll_\beta e^{-\lambda m/2}.
~~~

With (8) this gives the last assertion in (1).

## Any fixed additive interval about the real logarithmic width

Fix arbitrary reals $`u<v`$ and $`K_0>0`$. For a positive Mahler gap it suffices to prove $`g_{p,x}\ge c>0`$ on a density-one set of primes just for square multipliers with $`K_0\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$ satisfying

~~~math
                       u\lt Z_{p,x}-\log_2 p\lt v .
~~~

Here the comparison is with the real logarithm before rounding to an integer width, and the interval has fixed additive length in $`Z`$ itself. The intervals of primes witnessing a gap failure below are selected by the native counts. The freedom to prescribe an arbitrarily sparse set of widths in (2) concerns the earlier logarithmic tolerance. The exact integer count at the first binary collision is a separate realization. [Exact subset count at the first collision](exactly-n-subset-sums-at-the-first-collision-suffice-for-a-uniform-gap.md)

Suppose the gap fails and fix a proposed $`c>0`$. Write $`s=(v-u)/3`$ and $`\lambda=2^s>1`$. Fix one nontorsion unit $`\beta`$ with $`H`$ sufficiently small in terms of $`K_0,\lambda,c`$, in particular $`H<\min(c,\ln(4/3))`$. For each sufficiently large prime $`b`$, $`P(T^b)`$ is irreducible by the prime-power exclusion above. Put $`\alpha=\beta^{1/b}`$ and use its native discounted count $`\mathcal Z_b`$ from (3)–(5). Set

~~~math
                    \log_2 X=\mathcal Z_b-v+s,\qquad X\lt p\le\lambda X .
~~~

Since the first $`bd`$ sites are independent, $`\mathcal Z_b\ge(2r)^{bd}`$ by monotonicity of $`Y_j(\alpha)`$ in the discount sum. In this interval $`m=\lceil\log_2 p\rceil=\mathcal Z_b+O_{u,v}(1)`$, hence $`b=O_\beta(\ln m)`$ and $`m/b\to\infty`$.

Use degree-one ideals in the fixed field $`D=\mathbb Q(\sqrt\beta)`$, where the image $`y`$ of $`\beta`$ is a square. Their total weight in this interval is $`(\lambda-1+o_{D,\lambda}(1))X`$ with weight $`\ln p`$ per ideal, by the prime ideal theorem. Excluding orders at most $`K_0\sqrt{\lambda X}`$ costs at most $`O(K_0^2\lambda [D:\mathbb Q(\beta)]H X)+o_{D,\lambda,K_0}(X)`$, by summing the log norms of $`\beta^i-1`$ through that bound. Choose $`H`$ small enough that this leaves more than half the weight, using $`[D:\mathbb Q(\beta)]\le2`$. Brun–Titchmarsh removes the primes $`p\equiv1\bmod b`$ at a further cost $`o_{D,\lambda}(X)`$ because $`b`$ is prime, tends to infinity, and is $`O_\beta(\ln m)`$. At every surviving ideal the unique solution of $`x^b=y`$ is a square of the same order as $`y`$. A positive proportion of the rational primes in each interval carry such a mark, uniformly as $`b\to\infty`$ for the fixed source.

Any nonzero difference of native endpoints at width $`m`$ has log absolute norm at most $`bd\ln(2m)+mH<\ln p`$ eventually, since $`H<\ln(4/3)<\ln2`$. The marked root of $`P(T^b)`$ therefore has exactly the native partition at all widths through $`m`$. Equation (3) gives $`g_{p,x}\to h\le H<c`$. At all larger widths reduction can only decrease the count. For $`j\ge m`$, the native box bound in (3) gives $`Y_j(\alpha)\le[C_\beta(2+j/b)^d]^b e^{jH}`$. The logarithm of the bracketed prefactor, including its $`b`$th power, is $`o(j)`$ uniformly there because $`m/b\to\infty`$. Consequently the entire native discounted tail is $`O_\beta(\exp[-(\ln(4/3)-H)m/2])`$, so $`0\le\mathcal Z_b-Z_{p,x}=o(1)`$ uniformly. By the choice of $`X`$, $`\mathcal Z_b-\log_2p`$ lies between $`u+s`$ and $`v-s`$. The strict interval follows for all sufficiently large $`b`$. A density-zero set of rational primes contributes $`o_\lambda(X/\ln X)`$ to each fixed-ratio interval as $`X\to\infty`$, so it cannot contain all the violating marks. This proves the sufficiency. The uniform lower bound on this additive interval remains open.
