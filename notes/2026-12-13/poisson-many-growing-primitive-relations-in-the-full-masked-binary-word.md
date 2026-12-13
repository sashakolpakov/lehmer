# Poisson many growing primitive relations in the full masked binary word

Fix a mask density $`0<z<1`$ and a parameter $`\tau>0`$. There are widths $`n\to\infty`$, numbers $`a\asymp_z\ln n`$ and $`b=n/a`$, and $`2^{n-o(n)}`$ rational primes $`2^{n-1}<p<2^n`$ at each width with the following properties. Each prime has a multiplier $`x`$ of order at least $`p^{1/2-o(1)}`$. Its full ordinary binary sum has logarithmic support $`n\ln2-o(n)`$. At these same marks retain each of the original $`n`$ powers independently with probability $`z_n=(\tau/b)^{1/a}\to z`$. Write $`J`$ for the resulting mask and $`m=|J|`$.

The $`b`$ residue classes of sites modulo $`b`$ each have $`a`$ sites. The number $`L`$ of fully retained classes has distribution $`\mathop{\mathrm{Bin}}(b,\tau/b)`$ and tends to $`\mathop{\mathrm{Poisson}}(\tau)`$. In each full class, switching its single top bit against all its other bits is an allowed equality. With probability tending to one the following statements hold, uniformly in the selected primes and reducing marks.

* If $`z<\ln2/\ln3`$, **all** signed returns on $`J`$ are unions of independently oriented switches on full classes. Thus there are exactly $`L`$ primitive returns up to sign, every one has growing weight $`a`$, and the full signed-return polynomial on $`J`$ is $`(1+2w^a)^L`$ at every activity $`w`$. Each equality class of binary words is obtained by applying eligible switches independently.
* For every fixed $`z<1`$ all but an exponentially small fraction of the binary words on $`J`$ have exactly that equality class. Let $`Y_J`$ and $`C_J`$ be the ordinary support size and fair binary collision probability conditional on this *one* mask. Then jointly

```math
  2^a(m\ln2-\ln Y_J)=L+o_{\Pr}(1),\qquad
  2^{a-1}\ln(2^m C_J)=L+o_{\Pr}(1).                                  \tag{1}
```

There is also a bound on the **unmasked** signed-return polynomial at the same prime. Put $`u_n=1/2-n^{-1/3}`$. Counting oriented ternary words, including zero, gives

```math
  0\le Z_{n,x}(w)-(1+2w^a)^b\le e^{-n^{2/3}/2}
                  \quad(0\le w\le u_n).                                \tag{2}
```

In particular for $`z<1/2`$ the whole unmasked generating function at $`w=z_n`$ converges to $`e^{2\tau}`$. These high-order marks have almost maximal full binary growth while the probability of *some* ordinary collision on a mask tends to $`1-e^{-\tau}`$ in the first range. Equations (1) and (2) measure the mass and multiplicity of the full equality partition through the transition. A bound at the exceptional slow marks in the Lehmer reduction remains open. [Primitive counts forced at slow marks](how-many-primitive-signed-relations-small-binary-support-forces.md) · [Earlier fixed-source, fixed-arity first-collision threshold](the-sharp-random-block-threshold-for-an-ordinary-binary-collision.md)

## Exactly one relation in each ordinary residue class

Take even $`d\to\infty`$ and $`a=d+1`$. For $`b`$ choose a power of two within a factor two of $`\tau z^{-a}`$. Let $`\beta`$ be the real root in $`(1,2)`$ of

```math
                f_d(T)=T^d-(1+T+\cdots+T^{d-1}).
```

The other $`d-1`$ roots lie in the open unit disk. Indeed $`(T-1)f_d(T)=T^d(T-2)+1`$, and for $`r>1`$ sufficiently close to one we have $`r^d(2-r)>1`$. Rouché gives $`d`$ roots inside $`|T|=r`$ for the displayed product. Its only unit-circle zero is $`1`$, since $`|T|=|T-2|=1`$ forces $`T=1`$, and this root is simple. This leaves precisely one root outside, so $`f_d`$ is irreducible: a monic integral factor without the exterior root would have a nonzero integer constant of modulus less than one. Consequently $`N_{\mathbb Q(\beta)/\mathbb Q}(\beta)=-1`$.

Put $`\alpha=\beta^{1/b}>0`$. Each step of adjoining the positive square root doubles the degree. Indeed an element of rational norm $`-1`$ cannot be a square in its own field. The relative norm of its new square root is its negative, and the degree of the preceding field is even. The new rational norm is therefore again $`-1`$. In particular $`1,\alpha,\ldots,\alpha^{b-1}`$ are linearly independent over $`\mathbb Q(\beta)`$, the minimal polynomial of $`\alpha`$ is $`f_d(T^b)`$ and $`M(\alpha)=\beta`$.

At width $`n=ab`$ every ternary word splits into $`b`$ polynomials in $`\beta`$ of degree at most $`d`$, one per residue class. A vanishing word must vanish separately on each class. By irreducibility the class polynomial is either zero or $`\pm f_d`$. This proves the native formula $`Z_{n,\alpha}(w)=(1+2w^a)^b`$. On any fixed mask $`J`$ a nonzero class polynomial requires all its $`a`$ sites. A complete class has $`2^a-1`$ distinct binary sums, with exactly one pair of different binary words identified. All class readings are independent in the sense of unique addition. Hence exactly

```math
    Y^{\rm nat}_J=2^m(1-2^{-a})^L,\qquad
    C^{\rm nat}_J=2^{-m}(1+2^{1-a})^L .                                \tag{3}
```

## Realizing the radical at primes of its original binary width

Let $`E=\mathbb Q(\sqrt\beta)`$ and apply effective Chebotarev to the quadratic extension $`E(i)/E`$ for its nontrivial Frobenius. The relative extension is quadratic since the chosen copy of $`E`$ is real. The absolute degree of $`E(i)`$ is $`4d`$ and its absolute discriminant $`D`$ satisfies $`\ln D=O(d^2)`$. Indeed each difference between two roots of $`f_d`$ is at most four, bounding the logarithm of its polynomial discriminant by $`O(d^2)`$. In each subsequent quadratic extension the relative discriminant divides that of $`T^2-\beta`$ or $`T^2+1`$, respectively. The norm of $`\beta`$ is a unit.

For $`X=2^n`$ this gives at least $`X\exp[-O(d\ln(2d))]/\ln X`$ such prime ideals in $`(X/2,X]`$. For details, the additive error in effective Chebotarev is $`O(X\exp(-c\sqrt{\ln X/(4d)}))`$ and the range condition follows from $`d=O_z(\ln n)`$. If an exceptional zero $`\beta_0`$ occurs, Stark's bound gives $`1-\beta_0\ge\exp[-O(d\ln(2d))]`$ using the degree and discriminant just given. Even upon subtraction of its logarithmic integral the dyadic main term is at least a constant times

```math
       (X/\ln X)\min(1,(1-\beta_0)\ln X).
```

This follows by integrating $`(1-u^{\beta_0-1})/\ln u`$ over $`[X/2,X]`$. The error is smaller. Prime ideals of residue degree above one contribute $`O(d\sqrt X)`$ and each rational prime has at most $`2d`$ prime ideals in $`E`$. We obtain a set $`\mathcal P_n`$ of at least $`X\exp[-O(d\ln(2d))]/\ln X`$ distinct rational primes after adjusting the absolute constant. [Thorner and Zaman, equations (1-2) and (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf)

The degree-one reduction gives a root $`y`$ of $`f_d`$ that is a nonzero square. Inertness on adjoining $`i`$ gives $`p\equiv3\pmod4`$. The squares in $`\mathbb F_p^\times`$ form an odd-order cyclic group, so raising to the $`b`$th power permutes them. Thus $`x^b=y`$ has a solution in $`\mathbb F_p`$. Every such $`x`$ is a reduction of $`\alpha`$ through its minimal polynomial.

To control the orders of all reducing marks, remove prime divisors of the norms of $`\beta^j-1`$ for $`1\le j\le T=\lfloor\sqrt X\exp(-d^2)\rfloor`$. The product has logarithm at most $`O(dT+T^2)`$ since $`M(\beta)<2`$. This costs $`o(|\mathcal P_n|)`$ primes in the dyad. The remaining marks satisfy $`\mathop{\mathrm{ord}}(x)\ge\mathop{\mathrm{ord}}(y)>T=p^{1/2-o(1)}`$.

## Weighted prime sieve and the complete random fibers

A nonzero native evaluation of a ternary word $`W`$ of width $`n`$ has absolute norm at most $`n^{db}\beta^{n-1}`$ by bounding each conjugate. Therefore its norm has at most $`O(\ln n)`$ distinct prime divisors in the dyad. If this word vanishes at *any* reducing root for a prime, the prime divides that norm. All native zero words vanish at every reducing root.

For each prime sum $`u_n^{|\mathop{\mathrm{supp}}W|}`$ over all ternary words that vanish at some reducing root and are nonzero natively. Its mean over $`\mathcal P_n`$ is at most $`O(\ln n)(1+2u_n)^n/|\mathcal P_n|=\exp(-(1+o(1))n^{2/3})`$. Markov's inequality proves (2) on a relative proportion tending to one, simultaneously for all the roots and all smaller activities. At the fair collision activity $`1/2`$, increasing the activity from $`u_n`$ multiplies the polynomial by at most $`(1/(2u_n))^n`$. Thus $`\ln Z_{n,x}(1/2)=o(n)`$ from (2), $`b=n/a`$ and $`a\to\infty`$. The full fair collision probability is $`2^{-n}Z_{n,x}(1/2)`$; Cauchy–Schwarz yields the claimed full support exponent.

For the random mask, fix $`z<z'<1`$ with $`z'<\ln2/\ln3`$ if $`z`$ is below this threshold. Except with exponentially small probability, $`m\le z'n`$. On a specified mask in this range, there are $`3^m`$ possible signed words. The mean over primes of the number of newly vanishing signed words, allowing any reducing root, is at most $`O(\ln n)3^m/|\mathcal P_n|`$. When $`z'<\ln2/\ln3`$ this is exponentially small. Average first in the mask and then apply Markov in the prime. Outside a relative exceptional set of exponentially small size the complete masked partition is the native one with probability tending to one, uniformly in the root.

For every $`z'<1`$ use ordered pairs of binary words on the specified mask instead. Count the pairs with different native endpoints that become equal at any reducing root, and divide the count by $`2^m`$. Its prime mean is at most $`O(\ln n)2^m/|\mathcal P_n|`$, exponentially small. Averaging over masks with $`m\le z'n`$ and applying Markov in the prime and mask shows that this normalized count is at most $`e^{-c_z n}`$ with probability tending to one for almost all the primes. Intersect with the preceding good prime sets. The fraction of words whose fibers acquire extra members is at most this count. So are the normalized loss of native support $`(Y_J^{\rm nat}-Y_J)/2^m`$ and the scaled excess collision probability $`2^m(C_J-C_J^{\rm nat})`$, since merging native classes produces at least as many extra ordered pairs as the number of classes lost. Finally $`L`$ is tight, $`2^a`$ grows only polynomially in $`n`$, and (3) gives (1) by expanding the logarithms. For any fixed prime chosen in the good set these probabilities are over its original independently retained sites.

## One translated shape throughout a linear range of weights

One may also ensure that the *unmasked* prime has exactly one normalized primitive shape in the entire weight range $`1\le j\le\eta n`$ for every fixed $`\eta\in(0,1/2)`$ satisfying $`H_2(\eta)+\eta\ln2<\ln2`$. Here $`H_2(t)=-t\ln t-(1-t)\ln(1-t)`$. For instance $`\eta=1/5`$ works. There are only $`\exp(n(H_2(\eta)+\eta\ln2)+O(\ln n))`$ ternary words of those weights. The same norm sieve excludes every new vanishing word there after removing an exponentially small relative fraction of the primes. Each native primitive is a translate of $`f_d(T^b)`$ up to sign. Its weight is $`a`$, its degree $`db`$ and it has $`b`$ placements. Thus the translation-weighted normalized count at $`a`$ is $`1-db/n=1/a`$. Many genuinely different shapes, as required at a hypothetical slow mark by the primitive-count lower bound, impose an additional condition beyond the appearance of a growing-weight relation in a random mask.

## The same mean with overlapping translates

Keep the source but give each lane $`a+t-1`$ sites, where $`1\le t\le d=a-1`$, so now $`n=b(a+t-1)`$. Take $`z_n=(\tau/(tb))^{1/a}`$, which still tends to $`z`$ for $`b`$ as above. In a lane let $`N_j`$ count the fully retained length-$`a`$ windows among the $`t`$ possible starts. There is still only one normalized primitive shape below $`\eta n`$, now with $`bt`$ translates and translation-weighted normalized count $`t/(a+t-1)`$. The same prime sieve gives the preceding exact and approximate statements in their respective mask ranges, with native formulas

```math
 Z^{\rm nat}_J(w)=\prod_{j=1}^b(1+2N_j w^a),\qquad
 Y^{\rm nat}_J=2^m\prod_{j=1}^b(1-2^{-a}N_j),\qquad
 2^m C^{\rm nat}_J=\prod_{j=1}^b(1+2^{1-a}N_j).                      \tag{4}
```

Indeed write a native ternary return in one lane as $`f_d(T)\sum_{i<t}c_iT^i`$. Its quotient has integral coefficients by monic division. Set $`P_i=\sum_{r\le i}c_r`$ for $`0\le i<t`$, $`P_{-1}=0`$, $`S=P_{t-1}`$. The coefficient at $`i<t\le d`$ is $`-P_i`$, while that at $`d+i`$ is $`2P_i-P_{i-1}-S`$. All these coefficients are in $`\{-1,0,1\}`$. If $`S=0`$, a first nonzero $`P_i`$ is impossible by the latter constraint. If $`S=1`$, $`P_i`$ can only stay at zero or rise to one when $`P_{i-1}=0`$, and must stay at one once $`P_{i-1}=1`$. For $`S=-1`$ negate the coefficients. The complete list of nonzero returns in the lane is therefore $`\pm T^i f_d`$, $`0\le i<t`$.

Distinct shifts cannot give two different partners to the same binary word. Otherwise the difference of the two partners would also be a signed return, with quotient having two nonzero coefficients. For the same shift the original bits determine its only possible orientation. Each eligible shift therefore identifies a disjoint collection of pairs of words, with $`2^{m_j-a}`$ pairs for $`m_j`$ retained sites in the lane. This gives (4), including the exponent counts. The unmasked native polynomial is $`(1+2t w^a)^b`$; replacing the native term in (2) by this polynomial proves the uniform prime estimate by exactly the same norm bound. Its logarithm at $`u_n`$ is $`o(n)`$ even when $`t=d`$.

The starts contributing to $`N_j`$ form one interval, because two length-$`a`$ windows from this range always overlap. Consequently, for $`1\le r\le t`$,

```math
      g_r:=\mathbb E(N_j-r+1)_+=(t-r+1)z_n^{a+r-1}.
```

This counts strings of $`r`$ consecutive starts. Put $`g_{t+1}=g_{t+2}=0`$. Then $`\Pr(N_j=r)=g_r-2g_{r+1}+g_{r+2}`$. If $`t\to\infty`$ the number of lanes with exactly $`r`$ eligible shifts converges, jointly for any finitely many $`r`$, to independent Poisson variables of means $`\tau(1-z)^2 z^{r-1}`$. This is the multinomial rare-event limit using $`tbz_n^a=\tau`$. The probability of any lane with more than $`R`$ shifts is at most $`bg_{R+1}\le\tau z_n^R`$, uniformly. It follows that $`\sum_j N_j`$ converges to a compound Poisson variable: the number of clusters is Poisson of mean $`\tau(1-z)`$ and their independent sizes have mass $`(1-z)z^{r-1}`$ at $`r\ge1`$.

The two scaled quantities in (1) now differ from $`\sum_jN_j`$ by $`o_{\Pr}(1)`$. Indeed $`\sum_jN_j`$ is tight, and quadratic errors in the logarithms of (4) are at most $`O(2^{-a}(\sum_jN_j)^2)`$ after scaling. The transfer errors remain exponentially small. Both the single-window and overlapping-window constructions have mean $`\tau`$ primitive occurrences in their native masks. Their limiting probabilities of a collision are $`1-e^{-\tau}`$ and $`1-e^{-\tau(1-z)}`$, respectively, whenever the entire masked prime partition transfers. The same single normalized polynomial is responsible in both constructions.
