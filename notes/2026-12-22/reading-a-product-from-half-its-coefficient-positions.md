# Reading a product from half its coefficient positions

Multiply two binary polynomials of width $n$. Keep any $n$ consecutive coefficients out of the $2n$ positions, padding the product with a final zero. Evaluate just the retained part at the original multiplier modulo the original prime. How many values of the second factor can give that answer?

Under the hypotheses below, for a typical first factor **every answer leaves only $\exp(o(S))$ possibilities** for the value of the second, out of $\exp(S)$ possible values. This holds simultaneously for all the windows and all binary representatives. The window can even be split into many intervals. With $r$ factors, knowing $r-1$ typical factors still requires just $n$ of the $rn$ positions for this conclusion. Keeping an extra $o(n)$ positions suffices for exact recovery under the small-loss assumptions below.

## A uniform list bound

Let $p$ be an $n$-bit prime and $`x\in\mathbb F_p^\times`$. Let $\alpha$ be a nontorsion algebraic unit reducing to $x$ at a prime ideal above $p$ in the maximal order $`\mathcal O_K`$ of $K=\mathbb Q(\alpha)$. A reduction defined on $\mathbb Z[\alpha]$ suffices by taking a prime above its kernel. Set

~~~math
 \begin{aligned}
   d&=[K:\mathbb Q],\qquad H=\ln M(\alpha),\qquad D=d\ln(2n),
   \\ Y&=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},
                  \qquad S=\ln|Y| .
 \end{aligned}
~~~

Work along any sequence with

~~~math
        n\to\infty,\qquad H\to0,\qquad D=o(nH).                    \tag{1}
~~~

We will use $nH\le S\le nH+O(D)$. Under failure of uniform exponential growth the [irreducible minimum theorem (1)–(2)](../2026-12-19/selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) gives infinitely many dyadic bit lengths with (1) for every pair minimizing $S$ among $n$-bit primes and multipliers of order at least $n$.

Take integers $r\ge2$, $k\ge1$. One may fix $r$ or let it grow with $rH=o(1)$. Independently draw $r-1$ endpoints $`Z_i\in Y`$ with

~~~math
          \max_z\Pr(Z_i=z)\le e^{-S+\delta_i},\qquad
          \delta_i\ge0,\qquad \Delta=\sum_{i=1}^{r-1}\delta_i .
~~~

For a union $I$ of at most $k$ intervals of integer indices in $[0,rn)$ define

~~~math
  V_I=\sum_{j\in I}x^j [X^j]\left(F_1(X)\cdots F_{r-1}(X)G(X)\right).
~~~

Here all factors are binary polynomials of degree less than $n$, allowing zero. We require $`F_i(x)=Z_i`$. The last endpoint is $B=G(x)$.

**Theorem.** For $T\ge1$, except with probability at most

~~~math
                    e^{-T}+\sum_{i=1}^{r-1} e^{-S+\delta_i},         \tag{2}
~~~

all $`Z_i`$ are nonzero and the following holds simultaneously for all $I$ and all answers $`v\in\mathbb F_p`$. With an absolute constant $C$ put

~~~math
       L=\Delta+T+C\left((k+1)rD+
                  \frac{r\ln(2r) S}{\ln(2+S/D)}\right) .
~~~

Then

~~~math
       \boxed{\displaystyle
        \#\{B: V_I=v\text{ for some allowed representatives}\}
                       \le \exp\big((n-|I|)_+ H+L\big).}             \tag{3}
~~~

The representatives of **all** factors can vary inside this list. In the reverse direction, fixing all endpoints, including $B$, gives at most $\exp(O(krD))$ possible values of $`V_I`$.

For fixed $r$ the loss is $o(S)$ when $kD=o(S)$ and $\Delta+T=o(S)$. With growing $r$ it suffices that $\Delta+T=o(S)$, $rH=o(1)$, $(k+1)rD=o(S)$ and $r\ln(2r)=o(\ln(2+S/D))$. The probability bound tends to zero if also $T\to\infty$.

## Consequences for entropy

Fix any successful tuple and window. Choose any joint law of representatives and last endpoint obeying the requirements above, even one chosen after seeing that tuple and window. Use $`H_\infty`$ for minus log largest atom, $`H_2`$ for minus log collision probability, $`H_1`$ for Shannon entropy and $`H_0`$ for log support.

For every $`a\in\{0,1,2,\infty\}`$,

~~~math
 \boxed{\begin{aligned}
       H_a(V_I)&\ge H_a(B)-(n-|I|)_+ H-L ,
       \\ H_0(V_I)&\le\min(S,|I|H)+O((k+1)rD).
 \end{aligned}}                                                     \tag{4}
~~~

Indeed a value of $`V_I`$ has at most $`m=\exp((n-|I|)_+ H+L)`$ possible endpoints. This gives the first inequality directly for support and largest atom, and by $`H_1(B\mid V_I)\le\ln m`$ for Shannon entropy. For collision probability, Cauchy–Schwarz gives

~~~math
   \sum_v \Pr(V_I=v)^2
         \le m\sum_{v,b}\Pr(V_I=v,B=b)^2
         \le m\sum_b\Pr(B=b)^2 .
~~~

We prove the second line of (4) below. Thus when $`H_\infty(B)\ge S-\delta_r`$, all four quantities are within $`L+\delta_r+O((k+1)rD)`$ of $`\min(n,|I|)H`$. If the input hypothesis controls only collision entropy, the same conclusion holds for orders zero, one and two.

## Counting interval readings

All polynomials used for comparisons of readings have degree less than $rn$ and coefficients of absolute value at most $4n^{r-1}$. Indeed each product coefficient counts choices of $r-1$ indices with the remaining index then determined. A nonzero evaluation at $\alpha$ has log absolute field norm at most

~~~math
               rnH+d\ln(4r n^r)=o(n)<\ln p
~~~

for sufficiently large $n$ by (1) and $rH=o(1)$. Thus all these zero tests agree before and after reduction. In particular each endpoint in $Y$ has a unique lift as a binary sum at $\alpha$. We use the same symbols for the lifts in calculations in $K$.

We use the [ideal packing estimate (4)](all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates). For a nonzero integral ideal $\mathfrak b$ and positive radii $`R_\sigma`$ equal on conjugate pairs, the log number of its elements with $`|\sigma y|\le R_\sigma`$ is at most

~~~math
             \left(\sum_\sigma\ln R_\sigma-\ln N\mathfrak b\right)_+
                       +O(d).                                       \tag{5}
~~~

Here $N$ denotes ideal norm and we count all embeddings. Indeed every nonzero difference has absolute norm at least $N\mathfrak b$. Scaling by the radii gives separation at least $`(N\mathfrak b/\prod_\sigma R_\sigma)^{1/d}`$ in maximum norm. Packing balls of half this radius in the enlarged unit ball gives (5).

On an interval of length $l$ shift the first exponent to zero. With integer coefficients of absolute value at most $2n^{r-1}$, the radii $`2r n^r\max(1,|\sigma\alpha|)^l`$ suffice. Thus on a union $A$ of at most $h$ intervals in $[0,rn)$ the log number of possible evaluations is at most

~~~math
                        |A|H+O(hrD).                               \tag{6}
~~~

For binary coefficients the error is $O(hD)$ since $r\le n$ eventually by (1) and $rH=o(1)$. The [contracting volume bound (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives log binary support at least $lH$ on the whole interval $[0,l)$, as $H\le1/50$ eventually. At $l=n$ this proves the asserted bounds on $S$. At $l=rn$, put $J=[0,rn)\setminus I$ and write $`W_J`$ for the set of distinct binary readings at $\alpha$ on $J$. The full set is $`W_I+W_J`$. Subtract the binary upper bound on $I$ and use at most $k+1$ intervals for $J$ to obtain

~~~math
                 \ln|W_J|=|J|H+O((k+1)D).                         \tag{7}
~~~

There is one more bound needed when $`|I|>n`$. Two products with the same endpoints differ by a polynomial $`\sum c_jX^j`$ vanishing at $\alpha$. At a cut $a$ put

~~~math
          U_a=\sum_{j\ge a}c_j\alpha^{j-a}
                     =-\sum_{j\lt a}c_j\alpha^{j-a}\in\mathcal O_K .
~~~

Use the first expression where $`|\sigma\alpha|\le1`$ and the second elsewhere. Then $`|\sigma U_a|\le2r n^r`$ everywhere, giving $\exp(O(rD))$ possibilities by (5). For an interval $[a,b)$ the change in reading is $`\alpha^a U_a-\alpha^b U_b`$. Comparing to a single fixed product proves the reverse list bound for $k$ intervals. Together with $`|Y|=e^S`$ and (6) it proves the second inequality of (4).

## Counting tuples of divisors

For any nonzero $`u\in W_J-W_J`$ we have $\ln N((u))\le rnH+d\ln(rn)=O(rS)$. We claim

~~~math
 \ln\#\left\{(z_1,\ldots,z_{r-1})\in(Y\setminus\{0\})^{r-1}:
                    z_1\cdots z_{r-1}\mid u\text{ in }\mathcal O_K\right\}
            \ll \frac{r\ln(2r) S}{\ln(2+S/D)} .                    \tag{8}
~~~

First count ordered tuples of ideals with product dividing $(u)$. Factor $(u)$ into prime ideals and put $A=\sqrt{S/D}$, which tends to infinity. At most $dA$ prime ideals have norm at most $A$, since at most $d$ lie above each rational prime. Each exponent is $O(rS)$, so choosing the exponents for the $r-1$ ideals costs $O(rdA\ln(2n))=O(rAD)$ in the logarithm, using $r\le n$ and $S\le n\ln 2$. Above norm $A$ the sum of exponents is $O(rS/\ln A)$. Distribute each occurrence among the $r-1$ ideals or the unused factor. This costs at most $O(rS\ln r/\ln A)$.

For each prescribed principal ideal $\mathfrak b=(z)$, its possible generators $z\in Y$ have $`|\sigma z|\le n\max(1,|\sigma\alpha|)^n`$. The product of all moduli is $N\mathfrak b\ge1$, so their logs lie between $-(nH+D)$ and $nH+D$. Rounding each log up to the next integer gives at most $\exp(O(D))$ profiles. In a profile realized by some generator, the rounded logs sum to at most $\ln N\mathfrak b+d$. Taking these rounded numbers as log radii in (5) bounds the number of generators in that profile by $\exp(O(d))$. The total extra log cost is $O(rD)$. This proves (8), since $AD=\sqrt{SD}\ll S/\ln(2+S/D)$. We have used unique factorization of ideals only.

## Distinct residues give disjoint translates

Put $`Z=\prod_{i=1}^{r-1} Z_i`$ in $K$. For $Z\ne0$ let $`C_J(Z)`$ be the probability that two independent uniform elements of $`W_J`$ agree modulo the ideal $(Z)$. Define $`C_J(0)=0`$. By (8) and independence,

~~~math
        \mathbb E C_J(Z)
                \le |W_J|^{-1}
                 +\exp\left(-(r-1)S+\Delta
                        +O\left(\frac{r\ln(2r) S}{\ln(2+S/D)}\right)\right).
~~~

The first term accounts for equal elements. For each unequal pair every tuple contributing to the event is among the divisors in (8), and each tuple has mass at most $e^{-(r-1)S+\Delta}$.

There are at most $(rn+1)^{2k}$ choices of $I$ by recording interval endpoints and padding by empty intervals. Apply Markov's inequality at $e^T(rn+1)^{2k}$ times the displayed upper bound and take a union bound. Also exclude $Z=0$. The total excluded probability is at most (2). On the remaining tuples let $`R_J`$ be the number of residues occupied by $`W_J`$ modulo $(Z)$. Then $`R_J\ge1/C_J(Z)`$ by Cauchy–Schwarz. Using (7) and $S\ge nH$ gives, simultaneously,

~~~math
   \ln R_J\ge \min(|J|H,(r-1)nH)-\Delta-T
             -O\left((k+1)D+\frac{r\ln(2r) S}{\ln(2+S/D)}\right).    \tag{9}
~~~

Fix $v$ with a nonempty list in (3). Its retained reading has a *single* lift $`v_0`$ at $\alpha$ over all choices giving $v$, by the norm test on differences. For each last endpoint $B$ in the list choose any witnessing product. Then $`ZB-v_0`$ is its evaluation on $J$. Choose one $w$ from each of the $`R_J`$ residues. All elements

~~~math
                           w+ZB-v_0
~~~

are distinct as the residue representative and last endpoint vary. Equality forces equal representatives modulo $(Z)$, hence equal representatives, then equal endpoints by $Z\ne0$. All these elements have expressions supported on $J$ with coefficients at most $n^{r-1}+1$. Thus (6) bounds the log list size by

~~~math
               |J|H+O((k+1)rD)-\ln R_J .
~~~

Insert (9) and use $`|J|=rn-|I|`$ to obtain (3). The successful event used only the scalar endpoints, which explains the simultaneous assertion over all representatives.

## Exact recovery above the threshold

Keep (1), $r\ge2$ with $rH=o(1)$, $k\ge1$, $T\ge1$ and the independent scalar endpoints with the atom bounds in the theorem. Then, enlarging the absolute constant in $L$ if necessary, on the same event of probability at least one minus (2),

~~~math
 \boxed{\displaystyle
       |I|\ge n+L/H
        \quad\Longrightarrow\quad
      \#\{B: V_I=v\text{ for some allowed representatives}\}\le1 .}  \tag{10}
~~~

This is simultaneous in $I$ and $v$ and needs no assumption on the last endpoint. For fixed $r$, $kD=o(S)$, $\Delta=o(S)$ and $T=o(S)$ with $T\to\infty$, retaining any fixed proportion more than $n$ positions gives uniqueness with probability tending to one. At $`|I|=n`$, uniqueness can fail for every choice of scalar endpoints. Take $I=[(r-1)n,rn)$ and compare $G=0$ and $G=1$. Both readings vanish, since the product of the first $r-1$ factors has degree less than $(r-1)n$.

To prove (10), let $`U_J`$ consist of the nonzero values at $\alpha$ of polynomials on $J$ with integer coefficients of absolute value at most $2n^{r-1}$. By (6),

~~~math
               \ln(1+|U_J|)\le |J|H+O((k+1)rD).
~~~

Every such value has log absolute norm at most $rnH+d\ln(2r n^r)=O(rS)$. The proof of (8) uses only this norm bound on nonzero $u$. Thus the probability that $Z\ne0$ divides some member of $`U_J`$ is at most

~~~math
 \begin{aligned}
    &\exp\left(|J|H-(r-1)S+\Delta+
       O\left((k+1)rD+\frac{r\ln(2r) S}{\ln(2+S/D)}\right)\right)
     \\ &\hspace{15mm}\le
    \exp\left((n-|I|)H+\Delta+
       O\left((k+1)rD+\frac{r\ln(2r) S}{\ln(2+S/D)}\right)\right).
 \end{aligned}
~~~

In the range (10), summing over at most $(rn+1)^{2k}$ windows gives at most $e^{-T}/2$ for $C$ large enough. To get (3) and (10) together use $T+\ln2$ in the Markov step for (9), absorbing the additive constant into $L$, and exclude zero scalar endpoints only once.

On this event, two products with the same retained reading have the same lifted reading on $I$. Subtraction on $J$ therefore gives $Z(B-B')$. Distinct last endpoints would give a nonzero member of $`U_J`$ divisible by $Z$, which was excluded.

## Applying the result to short progressions

Assume (1) and now fix $r$. Take $q$ the first prime above $n$, and $a$ uniform among its nonzero residues. For $1\le t\le q$ put

~~~math
 P(u,t)=\{0\le i\lt n:i\bmod q\in u+a[0,t)\bmod q\},
                     \qquad \theta=t/q .
~~~

For every fixed $`0<\epsilon<1/2`$ there is $`C_\epsilon`$ such that, with probability at least $1-\epsilon$ in the step, every translate with $`\theta\ge C_\epsilon S/n`$ has

~~~math
       H_\infty\left(\sum_{i\in P(u,t)} b_i x^i\right)
                       \ge(1-\epsilon)S                            \tag{11}
~~~

for independent fair bits. Here we need the [retention argument](retention-at-a-constant-times-the-log-count.md#applying-the-bound-to-ordinary-binary-sums) at the **given lift**, since the infinitely many indices supplied by the irreducible minimum theorem need not belong to a particular set of density one. We detail this use.

By the norm comparison, every binary partition agrees at $\alpha$ and $x$. For a nonempty mask $M$ with minus log peak at most $`w|M|`$, its lattice cost at $\alpha$ satisfies

~~~math
  \min_\Lambda
       \left(\ln\det\Lambda+\sqrt w(|M|-\mathop{\mathrm{rank}}\Lambda)\right)
                     \le (1+o_{w\to0}(1))w|M| .
~~~

Here $\Lambda$ ranges over integer relation sublattices on $M$ at $\alpha$, with covolume in the span and $\det 0=1$. Indeed apply the [torsion-free scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with integer parameter $\lfloor1/w\rfloor$. Its threshold range includes $\sqrt w$ and its Fourier parameter is at most $1/4$ for small $w$. Fourier inversion and $`|\cos(y/2)|\le\exp(-(1-\cos y)/4)`$ then give the inequality. A minimizer has positive rank and log covolume per rank at most $`v=(1+o_{w\to0}(1))w`$.

Fix a small $\eta>0$ and take $w=(1-\eta)H/\theta$. If $M\subseteq P(u,t)$ violates the corresponding lower bound, the [pivot estimate (4)–(5)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks) for this $\alpha$ gives an interval of $t$ residues containing zero with mass at least

~~~math
              (e^{2H}-1)/(e^{2v}-1)\ge (1+\eta/2)\theta
~~~

in the truncated weights dilated by $a^{-1}\bmod q$, provided $\theta/H$ is sufficiently large in terms of $\eta$. By the [interval estimate (6)](retention-at-a-constant-times-the-log-count.md#intervals-in-the-finite-word) the probability at this length is $`O_\eta((H+1/q)/\theta)`$. For all lengths $`\theta\ge\theta_0=C_\epsilon S/n`$ take a grid starting at $`\lceil q\theta_0\rceil`$, rounding successive lengths up by a factor $1+\eta/4$ and capping at $q$. Sum the geometric bound with tolerance $\eta/2$. Each mask fits the next larger length and $`(1-\eta)(1+\eta/4+o(1))<1-\eta/2`$, as $`q\theta_0\to\infty`$. This gives the rate $(1-\eta)H/\theta$ simultaneously except with probability $`O_\eta(1/C_\epsilon)`$.

Finally the [size estimate for all translates](retaining-the-binary-count-on-progressions-of-vanishing-density.md#why-the-reference-can-use-ordinary-subset-sums) gives expected supremum of $`\big||P(u,t)|/n-\theta\big|`$ at most $O(\ln q/\sqrt n)=o(H)$ by the [unit degree bound](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) and $d\le n$. Hence $`|P(u,t)|=(1+o(1))\theta n`$ uniformly in this range with probability tending to one. Take $\eta=\epsilon/4$, use $nH\sim S$ and choose $`C_\epsilon`$ large enough. This proves (11).

Condition on any successful step. For each of the first $r-1$ slots and each such mask, sample one fair word on the mask, padded by zero elsewhere. Take the slots independent. Dependence between masks in a slot is arbitrary. There are at most $q^{2(r-1)}$ tuples of choices of masks. Apply (2) with $T=\sqrt S$, $`\delta_i=\epsilon S`$ and take a union bound over these tuples. Since $\ln q=o(\sqrt S)$ by the same degree bound, with probability tending to one (3) holds for **every tuple**. Use $kD=o(S)$. With fair bits on any allowed last mask, (4) now gives

~~~math
                  H_\infty(V_I)\ge\min(n,|I|)H-r\epsilon S-o(S) .
~~~

The last law is taken after fixing all earlier samples. The same union bound includes (10). In particular, for $`|I|\ge(1+\tau)n`$ with any fixed $\tau>(r-1)\epsilon$, the last endpoint is determined exactly for every sufficiently large $n$. All estimates are uniform over the indicated translates, lengths and windows.

If the factors use masks $`P(u_i,t_i)`$, every nonzero product coefficient has index modulo $q$ in

~~~math
             \sum_{i=1}^r u_i+a\left[0,1+\sum_{i=1}^r(t_i-1)\right)
                         \pmod q .
~~~

At lengths $`t_i=O_\epsilon(S)`$ this leaves only $`O_{r,\epsilon}(S)`$ possible positions in $[0,rn)$, since $q>n$. For two factors one may take $`t_1=\lceil C_\epsilon q S/n\rceil`$ and $`t_2=\lceil t_1/\lambda\rceil`$ for fixed $`0<\lambda<1`$. The product then uses at most $`(1+\lambda)t_2`$ residues, yet **each half** of the product separately gives the list bound (3).

This confines the surviving information to a sparse set of coefficients. The coefficients can have size $n^{r-1}$, and the readings of different windows can encode the same endpoint. Consequently the result alone supplies no contradiction to (1) and leaves uniform exponential growth open.
