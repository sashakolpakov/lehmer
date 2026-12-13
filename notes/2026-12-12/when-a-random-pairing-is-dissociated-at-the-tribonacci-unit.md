# When a random pairing is dissociated at the tribonacci unit

Let $`\beta_r>1`$ be the root of $`T^r=T^{r-1}+\cdots+T+1`$, $`r\ge3`$ fixed. For uniformly paired positions of the $`n`$ powers $`1,\beta_r,\ldots,\beta_r^{n-1}`$ at even width, let $`B_n`$ be the event that two different ways of choosing exactly one site per pair give the same sum. Then

```math
 \Pr(B_n)=\frac{(r+1)!}{2n^{r-1}}(1+o_r(1)).
```

In particular at the tribonacci unit the failure probability is $`12/n^2+o(n^{-2})`$, even though every run of four sites has an ordinary binary collision. This concerns *all* $`2^{n/2}`$ choices on one matching. At every sufficiently large scalar reduction of the tribonacci unit, the same conclusion holds at the natural even width. The result supplies a genuine geometric input with many unrestricted collisions at which a random pairing is fully dissociated with probability tending to one. At the golden ratio the fair normalized first moment still tends to one, but the unweighted expected number of pairing relations grows exponentially. [Exact first-moment formula](the-exponential-first-moment-of-the-random-pair-spectrum-at-a-fixed-unit.md)

## The finite graph of signed carries

Read a signed return from high to low, updating the current value by $`c\mapsto \beta_r c+d`$ with $`d\in\{-1,0,1\}`$. Any partial value that can complete to zero must satisfy $`|c|<1/(\beta_r-1)`$ by the finite geometric sum of the remaining negative powers. Define $`b_0=1`$, $`b_{j+1}=\beta_r b_j-1`$. One has $`b_r=0`$, $`b_{r-1}=1/\beta_r`$, and $`b_0>b_1>\cdots>b_{r-1}>0`$ from $`b_j=(1-(2-\beta_r)\beta_r^j)/(\beta_r-1)`$. From zero one can stay or move to $`\pm b_0`$. From $`b_j`$ for $`0\le j<r-1`$ only digit $`-1`$ is possible, taking the path to $`b_{j+1}`$. In fact $`\beta_r b_j\ge 1+1/\beta_r\ge 1/(\beta_r-1)`$ because $`\beta_r\ge\phi`$, where $`\phi`$ is the golden ratio. The condition on a partial value is strict even when $`r=2`$. From $`b_{r-1}`$ digit $`-1`$ returns to zero, and digit zero goes back to $`b_0`$. No other move stays eligible. The negative states have the sign-reversed transitions. This exhausts the states reachable and completable from zero.

Each nonzero digit has weight $`s`$. For $`s>0`$ the transition graph is irreducible and aperiodic, with a self-loop at zero. Its positive leading eigenvalue $`L_r(s)`$ therefore gives the pressure $`\Lambda_r(s)=\log L_r(s)`$ of returning signed words. Combining the two equal-sign sectors in the Perron eigenvector gives the simple defining equation

```math
 (L-1)(L^r-s^{r-1})=2s^{r+1},\qquad L>\max(1,s^{(r-1)/r}).           \tag{1}
```

Indeed the nonzero sector has a cycle of length $`r`$ and weight $`s^{r-1}`$, and an excursion from zero around that sector and back has elementary length $`r+1`$ and weight $`s^{r+1}`$ for each initial sign. Equivalently the positive Perron equations at $`b_j`$ eliminate all the nonzero coordinates to give (1).

## A gap for the unweighted relation count

For one fixed matching, choose either orientation to define its differences. Every assignment of $`0,+1,-1`$ to these differences that sums to zero is a matching relation. A nonzero one exists exactly on $`B_n`$. Let $`N_M`$ count the nonzero relations, including both signs. Its expectation plus one is exactly the beta integral for $`\rho=1/2`$ in the first-moment formula. This is the unweighted count of all signed relations.

At $`r\ge3`$, (1) gives the strict inequality $`L_r(s)<L_*(s)=\sqrt{1+2s^2}`$ for all $`s>0`$. The test value is larger than both $`1`$ and $`s^{(r-1)/r}`$. Substitution and $`L_*-1=2s^2/(L_*+1)`$ reduce the test to

```math
 L_*^r>(L_*+2)s^{r-1}.
```

Indeed $`(L_*/s)^2=2+s^{-2}`$, and $`L_*(1+s^{-2})>\sqrt2(s+s^{-1})>2`$. At infinity $`L_r(s)/s\to2^{1/(r+1)}<\sqrt2`$ by (1). Thus the normalized integral off any fixed neighborhood of $`s=0`$ is exponentially small, using $`Z_n^0(s)\le Z_n(s)\le L_r(s)^n`$. No unweighted error is lost at $`s=\infty`$.

## The first balanced returns

A primitive excursion here means one uninterrupted excursion of the finite carry graph away from zero. Its initial digit is one sign. Its $`r`$ final and intermediate nonzero digits have the opposite sign in the shortest excursion. An additional lap before the final return adds $`r-1`$ nonzero digits of that opposite sign and one zero. Consequently a single excursion never has zero sum of its *digits*. The shortest one has $`j=r+1`$ consecutive nonzero digits, with the initial site of one sign and the other $`r`$ of the opposite sign. Every balanced return requires at least two excursions. With exactly two shortest excursions the signs must be opposite.

For sufficiently small $`s`$ the total weight of excursion types per possible start is $`2s^j/(1-s^{r-1})`$. A choice of $`k`$ ordered starts has at most $`n^k/k!`$ possibilities; allowing overlapping or overhanging excursions bounds their total from above. After removing the zero word and the opposite pairs of shortest excursions, the remaining balanced return weight is at most

```math
 O_r\!\left(n^2s^{2j+r-1}+(n s^j)^3 e^{C_r n s^j}\right).            \tag{2}
```

The first term allows two excursions with at least one additional lap. The second sums three or more excursions. In the beta integral write $`s=\tfrac12\sqrt{2z/(1-z)}`$. Near zero $`s=O(\sqrt z)`$, and $`(1-z)^m`$ absorbs $`\exp(C_rn s^j)`$ after taking a sufficiently small fixed neighborhood, since $`j>2`$. A power $`s^a`$ there integrates to $`O_r(n^{-a/2})`$ against the normalized weight, also after reserving half its exponential decay. Thus (2) contributes $`o_r(n^{2-j})`$. Its portion off that neighborhood is bounded by the preceding exponential gap.

An unordered placement of two disjoint length-$`j`$ intervals with opposite types supplies one return up to sign, including when the two intervals abut. There are $`n^2/2+O_r(n)`$ such placements. For each, its $`j`$ plus sites must match bijectively to its $`j`$ minus sites. The probability equals

```math
  \frac{j!}{(n-1)(n-3)\cdots(n-2j+1)}=j!\,n^{-j}(1+O_r(n^{-1})).
```

A successful placement gives two nonzero signed relations. Therefore $`\mathbb E N_M=j!n^{2-j}(1+o_r(1))`$, and nonleading relations have total expected count $`o_r(n^{2-j})`$.

It remains to count successful placements as events. For two different placements, form the union of their four intervals, allowing a shared interval. Write $`c`$ for the number of components in their intersection graph (abutting without intersection may be treated as disjoint), and $`v`$ for the number of sites in their union. There are $`O_r(n^c)`$ placement pairs at each shape, and only $`O_r(1)`$ shapes. Success requires that every site in the union be matched within the union, with probability $`O_r(n^{-v/2})`$, or zero for odd $`v`$. For $`c=4,3`$ one has respectively $`v=4j`$ and $`v\ge3j`$, giving $`c-v/2<2-j`$ since $`j>2`$. For $`c=1`$ use $`v\ge2j`$. For $`c=2`$ distinct placements give $`v>2j`$: otherwise the two placements cover the same union, and its partition into two disjoint equal-length intervals is fixed by its least site. Thus all pair intersections total $`o_r(n^{2-j})`$. The first two Bonferroni inequalities and the bound on nonleading events prove the stated probability.

The tribonacci cubic is irreducible by the rational root test. Its two nonreal conjugates have equal modulus $`\beta_3^{-1/2}<1`$, as seen from its derivative and the product of roots. Hence $`M(\beta_3)=\beta_3<2`$. The nonzero norm bound $`n^3\beta_3^{n-1}<p`$ at the natural even width transfers every ordinary binary equality simultaneously, hence all pairing events at every sufficiently large prime admitting a scalar reduction. For $`r>3`$ the native calculation above already proves the assertion.

## The golden ratio separates two notions of successful pairing

For $`r=2`$ and fair choices the normalization in the integral has $`\rho=1`$. The root in (1) satisfies $`L_2(s)<\sqrt{1+4s^2}`$ on $`0<s\le1/2`$. For $`L_*=\sqrt{1+4s^2}`$, it suffices that $`2(1+4s^2-s)>s(L_*+1)`$. The left side is at least $`15/8`$ and the right side at most $`(1+\sqrt2)/2`$. By the folding inequality this bounds the normalized pressure on every compact set away from zero. Its limit at infinity has a strict gap by (1). In the small-$`s`$ region the two-excursion estimate (2) and the leading balanced placements still apply, now weighted by $`(2\rho)^{-j}=2^{-3}`$ for their three nonzero matching edges. Thus the normalized fair collision at even widths is

```math
 (1-t)^{-n/2} C_n=1+\frac{3}{4n}+o(n^{-1}),\qquad t=1/2.
```

In particular a uniformly sampled transversal of a uniform matching has probability at most $`(3/4+o(1))/n`$ of having any other transversal at the same value: conditional on that transversal the number of alternatives has this expectation after averaging. In contrast, at $`\rho=1/2`$ the value $`s=1`$ in (1) gives $`L_2(1)>\sqrt3`$, since $`(\sqrt3-1)(3-1)<2`$. The expected *unweighted* number of all signed pairing relations grows exponentially by the unrestricted positive integral. This expectation alone does not determine the probability of full dissociation at the golden ratio. The fair-word collision estimate transfers at each sufficiently large reducing prime since $`M(\phi)=\phi<2`$.

## An exact count at finite width

Write $R_{k,k}$ for the number of returning signed words with $k$ sites of each sign. Beyond $R_{0,0}=1$, the excursion decomposition gives

```math
 R_{k,k}=\sum_{\substack{h\ge1,\ a\ge2,\ a+2rh\le n\\k=a+(r-1)h}}
 \binom{n-2rh}{a}\sum_{i=1}^{a-1}
 \binom ai\binom{h-1}{i-1}\binom{h-1}{a-i-1}.
```

Use zero for binomial coefficients outside their range. To see the formula, give each excursion a positive integer recording one plus its number of additional laps. The sum of these integers must be the same value $h$ for the positive and negative initial signs. For $a$ excursions with $i$ initial signs positive, the two compositions of $h$ and the choice of the $i$ positive slots give the inner sum. The excursions jointly occupy $a+2rh$ sites, of which $2a+2(r-1)h$ are nonzero. Placing them in their prescribed order gives the outer binomial factor.

As an independent finite check, direct enumeration at tribonacci width twelve finds 1,055 failing matchings among all 10,395. The exact count above gives normalized fair collision excess $1/77$, also obtained by counting endpoints for every one of those matchings. At width 480 the count gives $n^2\mathbb E N_M=24.2213$ to four decimals, against the limiting value $24$. For the golden ratio at the same width, $n(Y_n-1)=0.7674$, against $3/4$.
