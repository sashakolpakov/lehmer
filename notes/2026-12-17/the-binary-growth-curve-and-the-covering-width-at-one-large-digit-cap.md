# The binary growth curve and the covering width at one large digit cap

For a prime $`p`$ and a nonzero multiplier $`x`$ let $`S_j`$ be the distinct subset sums of $`1,x,\ldots,x^{j-1}`$ in the prime field. Let $`K_j`$ denote the smallest integer $`t`$ for which $`tS_j=\mathbb F_p`$, where $`tS_j`$ is the sum of $`t`$ copies of $`S_j`$. Equivalently each digit lies between zero and $`t`$. Set $`L=\ln p`$, $`n=\lceil\log_2p\rceil`$, $`y=\ln K_n`$ and $`g=\ln|S_n|/n`$. Assume $`\mathop{\mathrm{ord}}_p x\ge n`$.

Consider the multipliers passing the single test $`y\ge(\ln(2n))^4`$. At these multipliers, a small ordinary binary rate predicts the whole subsequent growth curve and the width needed for exact coverage with one specified alphabet. There exists an absolute $`C`$ such that, for $`t_n=\lceil C\sqrt{\ln(2n)}\rceil`$ and $`T=\min\{j:t_nS_j=\mathbb F_p\}`$, one has along **every** sequence of passing inputs with $`p\to\infty`$ and $`g\to0`$,

~~~math
 \sup_{j\ge n}\left|\frac{\ln|S_j|}{\min\{jg,L\}}-1\right|\longrightarrow0,
 \qquad \frac{gT}{L}\longrightarrow1 .
 \tag{1}
~~~

One can also read this same rate from the scalar covering caps on just the first half and the full word. For $`m=\lfloor n/2\rfloor`$ put

~~~math
 \widehat H=\frac{L(\ln K_m-\ln K_n)}{n\ln K_m-m\ln K_n}.
~~~

Then $`g/\widehat H\to1`$ on the sequences in (1). The two-width formula uses only scalar covering caps and recovers the full interval of source log measures below $`\ln2`$ on the passing class, as quantified below. [Individual and joint covers at one prime](reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md)

A finite-group consequence at these same multipliers holds without assuming a vanishing rate. If $`T\le Bn`$ for a fixed $`B\ge1`$, then

~~~math
                  g\ \ge\ \frac{1-2^{-2/B}}{2}-o(1).
 \tag{2}
~~~

These estimates hold at every sufficiently large prime. A positive gap is equivalent to the existence of a finite $`B`$ bounding $`T/n`$ on this class, even upon restricting to any fixed density-one set of primes. The bound on $`T/n`$ for all passing inputs remains open.

## Reading the source from the two scalar caps

The scalar failed-cover inequality at width $`n`$ gives a marked monic irreducible nontorsion unit polynomial $`P`$ with degree $`d\ll L/y`$ and $`H=\ln M(P)<L/n`$. Its root $`\alpha`$ has the same full binary partition as $`x`$ at width $`n`$. The scalar inverse and native packing give $`y=(L-nH)/d+O(\ln(2n))`$. These facts use only the scalar part of the cited proof. In particular $`L-nH\gg dy`$ on this class. [Failed scalar cover and height identification](reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#identifying-all-native-factors-seen-at-these-caps)

The same failed-cover inequality works at $`m=\lfloor n/2\rfloor`$ since $`K_m\ge K_n`$. Its marked primitive irreducible factor $`Q`$ has degree $`O(L/y)`$ and $`\ln M(Q)<L/m=O(1)`$. If $`P,Q`$ differ up to sign, $`p`$ divides their nonzero resultant. With $`D=\deg(PQ)`$ the product discriminant gives $`2\ln|\mathop{\mathrm{Res}}(P,Q)|\le D\ln D+2(D-1)\ln M(PQ)=o(L)`$, which excludes that possibility even for nonmonic $`Q`$. At either width $`j=m,n`$ the inverse gives $`L>(j-2k)\ln M(F)+wk`$, with $`k\ge d`$, $`P\mid F`$, $`2k<j`$ and $`w=\ln K_j-\tfrac12\ln\ln(2j)-O(1)>2H`$. Hence $`\ln K_j\le(L-jH)/d+O(\ln\ln(3n))`$. The native covering inequality $`L\le(j-1)H+d\ln(1+2jK_j)`$ gives the other direction. [Resultant bound and native packing](reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#identifying-all-native-factors-seen-at-these-caps)

The two logarithms therefore approximate $`(L-jH)/d`$ to $`O(\ln(2n))`$. The denominator in $`\widehat H`$ before the errors is $`(n-m)L/d`$. Substitution gives

~~~math
 |\widehat H-H|\ll d\ln(2n)/n\ll \ln(2n)/y .
 \tag{3}
~~~

For the actual binary rate, the native atom bound, full transfer and packing give

~~~math
       (1-e^{-2H})/2\ \le\ g\ \le\ H+O(d\ln(2n)/n).
 \tag{4}
~~~

Voutier's height bound and bounded-degree finiteness imply $`H\gg(\ln\ln n/\ln n)^3`$ uniformly since $`d=O(n)`$. The additive errors in (3) and (4) are $`o(H)`$ under the chosen test. If $`g\to0`$, (4) gives $`H\to0`$ and then $`g/H\to1`$, which proves the cap reading. [Native atom bound](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision) · [Voutier's height bound](https://arxiv.org/abs/1211.3110)

## The whole range of covering alphabets

Let $`T(t)=\min\{j:tS_j=\mathbb F_p\}`$. There is an absolute $`C`$ such that uniformly on all passing inputs and all integers $`\lceil C\sqrt{\ln(2n)}\rceil\le t\le K_n`$,

~~~math
 H T(t)=L-d\ln t+O(d\ln(2n)+H).
 \tag{5}
~~~

Consequently the following prediction requires only the two measured covering caps, even when $`t`$ is chosen after seeing the multiplier,

~~~math
 T(t)=(1+o(1))\left(n+(n-m)\frac{\ln(K_n/t)}{\ln(K_m/K_n)}\right).
 \tag{6}
~~~

To prove the upper bound in (5), put $`J=\max(n,\lceil(L-d\ln t+C_1d\ln\ln(3n))/H\rceil)`$. Here $`J\ll n(\ln n)^3`$ by the height bound and $`d\ln\ln(3n)=o(L)`$. Suppose $`K_J>t`$. Apply the scalar failed-cover inequality at $`J`$ with $`w=\ln K_J-\tfrac12\ln\ln(2J)-C_0`$. By taking $`C`$ large we have $`w\ge 10`$, so the size hypotheses $`w>2L/J`$ and $`\lfloor L/w\rfloor\le(J-2)/2`$ hold. It supplies a marked irreducible $`Q`$ of degree $`e\le L/10`$, with $`\ln M(Q)<L/J\le L/n<\ln2`$. The endpoint coefficient argument makes $`Q`$ monic up to sign with unit constant term.

The two marked factors must coincide. Indeed take $`U=L/10`$ and $`v=\lceil\sqrt{U/d}\rceil`$ in the confluent Vandermonde bound. Eventually $`d\le U`$. For distinct $`P,Q`$, with $`N=dv+e`$, it gives

~~~math
 \ln|\mathop{\mathrm{Res}}(P,Q)|
   \le \frac{dv+e/v}{2}\ln N+(N-1)(H+\ln M(Q)/v)\lt L .
~~~

For the strict inequality, $`dv\le\sqrt{dU}+d=o(L)`$, $`e/v\le\sqrt{dU}`$ and $`\sqrt{dU}\ln(3L)=o(L)`$ since $`d\ll L/(\ln(2n))^4`$. The second term is at most $`(L/10+o(L))\,2\ln2`$. A nonzero resultant divisible by $`p`$ cannot meet the bound. This step handles the possibility that $`Q`$ has degree comparable to $`n`$ at the smallest tested alphabet. [Confluent resultant estimate, equation (3)](../2026-12-16/all-prime-pointwise-cutoff-from-a-slow-original-binary-word.md#a-resultant-with-unequal-degrees)

As $`Q=P`$, the inverse inequality yields $`L>JH+(w-2H)d`$. But $`w\ge\ln t-\tfrac12\ln\ln(2J)-C_0`$, contrary to the choice of $`J`$ for a sufficiently large absolute $`C_1`$. Thus $`T(t)\le J`$. In the case $`J=n`$ the upper estimate in (5) also follows from $`\ln t\le y\le(L-nH)/d+O(\ln\ln(3n))`$. For the reverse estimate, native packing at the covering width gives $`L\le (T(t)-1)H+d\ln(1+2T(t)t)`$. The bound already proved on $`J`$ gives $`\ln(1+2T(t)t)\le\ln t+O(\ln(2n))`$.

To derive (6), subtract the scalar estimates at $`m,n`$. They give $`\ln(K_m/K_n)=(n-m)H/d+O(\ln(2n))`$. The error relative to the main term is $`o(1)`$ since $`d\ln(2n)/(nH)=o(1)`$. Also $`L-d\ln t=nH+d\ln(K_n/t)+O(d\ln(2n))`$. The right side before its error is at least $`nH`$, which proves uniform relative accuracy throughout (6).

Taking $`t=t_n`$ in (5) gives $`HT/L=1+o(1)`$, uniformly on all passing inputs. This holds also for the entirely specified choice $`t=\lceil\ln(2n)\rceil`$. Together with (4) it gives (2) and the second assertion of (1).

## The original binary growth curve

Let $`j_*=\lfloor(L-3d\ln(2n))/H\rfloor`$. This is at least $`n`$ eventually since $`L-nH\gg dy`$. Also $`j_*\ll n(\ln n)^3`$. For every $`i\le j_*`$, the difference $`V`$ of any two binary words of width $`i`$ coprime to $`P`$ has absolute resultant at most $`i^d e^{(i-1)H}<p`$, since $`\ln j_*\le 2\ln(2n)`$ eventually. Thus the entire binary partition at $`i`$ agrees with that at $`\alpha`$. For any $`j\ge n`$ use the native atom bound at $`i=\min(j,j_*)`$ and monotonicity to get

~~~math
 \ln |S_j|\ge \min(j,j_*)\, (1-e^{-2H})/2 .
~~~

If $`g\to0`$ we have $`g/H\to1`$, $`H\to0`$, and $`j_*H/L\to1`$. This proves the lower estimate uniformly in (1). For $`n\le j\le\lceil L/H\rceil`$ the native packing estimate is $`\ln|S_j|\le jH+O(d\ln(2n))`$, with error $`o(jH)`$. For every $`j`$ one also has $`|S_j|\le p`$. These give the upper estimate.

Finally write $`h=\inf_P\ln M(P)`$ over nontorsion units. Along any fixed density-one set of primes the upper limit of the largest $`T/n`$ among passing multipliers is exactly $`\ln2/h`$, interpreted as $`+\infty`$ for $`h=0`$, with maximum zero at an empty prime. The upper estimate follows from $`HT/L=1+o(1)`$. For the reverse take any fixed unit of log measure $`H_0=\ln M(P_0)<\ln2`$ arbitrarily close to $`h`$. A positive proportion of primes carry an eligible reduction with $`\ln K_n=(L-nH_0)/\deg P_0+O_{P_0}(\ln n)`$. These pass the test. The small-degree resultant bound at width $`n`$ identifies the recovered polynomial with $`P_0`$ on these primes. Thus $`T/n\to\ln2/H_0`$ along them. This verifies that the restriction in (1) retains the full gap question. [Fixed-source cap and prime selection](reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#recovering-the-rate-at-the-original-prime)

The exact upper limit $`\ln2/h`$ and (5) already hold on the larger class $`y\ge(\ln(2n))^2`$. Indeed the scalar inverse gives $`d\le(1+o(1))L/y`$. In the confluent determinant estimate at $`J`$ the first term is at most $`(1/\sqrt{10}+o(1))L`$, since $`dv+e/v\le2\sqrt{dL/10}+d`$. The second still costs at most $`(2\ln2/10+o(1))L`$. Their sum is less than $`L`$, and $`d\ln(2n)=o(L)`$ suffices for $`HT/L\to1`$. The stronger fourth-power test ensures the relative error $`d\ln(2n)/(nH)=o(1)`$ for the binary and two-cap predictions.
