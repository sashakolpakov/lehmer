# The largest colored reading on long sign runs at a real power radix

Let $`\beta=e^H>1`$. Give each of $`m`$ distinct integer powers of $`\beta`$ a prescribed sign, read them in exponent order, and let $`R`$ count the runs of equal signs on the occupied sites. Color each site by one of $`b`$ labeled colors. Write $`C_b(W;t)`$ for the number of colorings having a prescribed vector $`t`$ of $`b`$ signed sums. Write $`Z(W)`$ for the number of unordered primitive partitions of a zero word. We obtain the following successive-limit bounds, with the widths tending to infinity at each fixed radix before $`H`$ tends to zero.

* For any fixed choice $`b=b(H)`$, if $`R=o(m)`$ then $`\limsup H(\max_t C_b(W;t))^{1/m}\le1/e`$. On a single constant-sign run the upper estimate is uniform even if the palette varies with the width.
* If $`R\ln(2+R)=o(m)`$ then $`\limsup H Z(W)^{1/m}\le1/e`$. Neither a bound on the sizes of the parts nor one on the sign changes inside all parts combined is needed.
* For a Salem radix, on a mask occupying $`m=n-o(n)`$ of the first $`n`$ sites, with $`R=o(n)`$, the first inequality is sharp whenever $`\liminf bH\ge1`$. More precisely, $`H(\max_t C_b(W;t))^{1/m}\to1/e`$ in the successive upper and lower limits. The negative logarithm of the largest atom per occupied site is $`\ln(bH)+1+o(1)`$.

In the remaining critical range $`bH\to u\in(0,1)`$ the sharp Salem limit for $`H(\max_t C_b)^{1/m}`$ is $`u e^{-u}`$, and the limiting negative log peak per site is $`u`$.

The proofs of the two upper estimates require only the indicated positive real embedding. Exponent gaps are unrestricted. The sharpness assertion concerns the largest atom across the possible targets. The Salem primitive-partition upper constant $`1/e`$ exceeds the $`1/22`$ in the [necessary condition under failure](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md). [Previous bounds from sign runs inside parts](how-sign-runs-and-exponent-gaps-bound-primitive-partitions-at-a-salem-number.md)

## Reading an assignment from its largest power

Let $`q=\beta-1`$ and $`A=\beta/q`$. Scan every exponent from high to low, including unoccupied positions. For color $`j`$, subtract its assignments so far from its target. At a site of exponent $`i`$ in a sign run $`\sigma`$, let $`x_j`$ be the positive part of this remaining value times $`\sigma\beta^{-i}`$. Along every extendable history the sum of the absolute values of all the normalized remaining targets is at most $`\sum_{\ell\ge0}\beta^{-\ell}=A`$. In particular $`\sum_j x_j\le A`$. Within a run, serving color $`j`$ at the current site replaces $`x_j`$ at the next exponent by $`\beta(x_j-1)_+`$ and every other $`x_l`$ by $`\beta x_l`$. At an unoccupied site all coordinates simply scale by $`\beta`$.

Fix $`0<\eta<1/2`$. Call a choice regular if $`x_j\ge1-\eta`$. Otherwise after service its remaining target has sign opposite to the run and magnitude at least $`\eta\beta^i`$. All later assignments to that color in the same run increase the magnitude. If $`a`$ is the bottom exponent in the run, its remaining target there must be served from disjoint sites below $`a`$ and thus has magnitude less than $`\beta^a/q`$. Consequently such an irregular choice can occur only at $`i`$ with $`\beta^{i-a}<1/(q\eta)`$. Over all runs there are $`O_{\beta,\eta}(R)`$ possible irregular positions. This argument allows repeated irregular visits to the same color. On a single constant-sign run every feasible assignment is regular, since the entire remaining target of its chosen color is supplied by sites of that sign.

For primitive partitions the target of every part is zero. Canonically label each part by its order of first use. An opening is irregular, so there are only $`O_{\beta,\eta}(R)`$ labels in any history. Close a part when its partial sum first returns to zero. A primitive part has no earlier zero prefix. Recording the label choices therefore encodes the partition. Branching at irregular sites costs at most $`O_{\beta,\eta}(R\ln(2+R))`$ in log count. In the prescribed-target estimate there are $`b`$ labels and the cost is $`O_{\beta,\eta}(R\ln(2+b))`$.

## A potential from the Dickman function

Write $`\rho(u)=1`$ on $`[0,1]`$ and $`u\rho'(u)=-\rho(u-1)`$ for $`u>1`$. The function is positive and log-concave. Its right logarithmic derivative with a minus sign, $`\lambda=-(\ln\rho)'_+`$, is nondecreasing and vanishes below one. At $`u=1`$ take $`\lambda(1)=1`$. [Hildebrand's log-concavity theorem, stated as Theorem 3.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v188-n1-p02-p.pdf#page=15)

There are arbitrarily large integers $`M`$ with $`\lambda(M)-\lambda(M-1)=o(1)`$. Indeed $`u\rho(u)=\int_{u-1}^u\rho(t)\,dt\ge\rho(u-1/2)/2`$ for $`u\ge1`$. Iteration gives $`-\ln\rho(2M)=O(M\ln M)`$, so monotonicity and integration on $`[M,2M]`$ give $`\lambda(M)=O(\ln M)`$. Along the indicated subsequence, writing $`B=\lambda(M)`$, the delay equation gives

```math
 \frac{e^B}{MB}
 =\exp\left(B-\int_{M-1}^M\lambda(v)\,dv\right)=1+o(1).
```

For a fixed such $`M>3`$ let $`f(x)=\exp(-\int_0^x\min(\lambda(v+\eta),B)\,dv)`$ on $`x\ge0`$. Its log is concave and has slope between $`-B`$ and zero. For $`x\ge1-\eta`$ put $`r(x)=f((x-1)_+)/f(x)`$. We have

```math
 x\min(\lambda(x+\eta),B)\ \ge\ c\,r(x),\qquad
 c=\min(1-\eta,(M-\eta)B e^{-B}).
```

In fact for $`x+\eta\le M`$, the delay equation identifies the left side with $`x r(x)/(x+\eta)`$. This includes $`x<1`$, since both possible numerator arguments of $`\rho`$ then lie in $`[0,1]`$. For $`x+\eta\ge M`$, the left side is at least $`(M-\eta)B`$ and $`r(x)\le e^B`$.

Give a history the potential $`\prod_j f(x_j)`$. It stays in $`[e^{-BA},1]`$, independently of the number of labels. By concavity and the preceding derivative bound, simultaneous scaling of all coordinates by $`\beta`$ multiplies the potential by at most $`e^{-qcS}`$, where $`S=\sum_{x_j\ge1-\eta}r(x_j)`$. Serving one regular label instead introduces the additional ratio

```math
 \frac{f(\beta(x_j-1)_+)}{f(\beta x_j)}
 \ \le\ e^{C_M q} r(x_j).
```

For $`x_j\le M+2`$ this follows from the bound $`B`$ on the log slope, with $`C_M=2(M+2)B`$. Above $`M+2`$ the log is linear throughout the comparison and the extra factor is $`e^{Bq}`$. Thus the sum of the potential ratios over all regular children is at most

```math
 e^{C_Mq}\,S e^{-qcS}\ \le
 \ L_{\beta,\eta,M}=\frac{e^{C_Mq}}{eqc}.
```

A missing site has potential ratio at most one. Resetting the orientation of the potential at a change of sign costs at most $`e^{BA}`$. At an irregular step each permitted choice has potential ratio at most $`e^{BA}`$. The candidate irregular positions were fixed by the mask and the sign changes. Sum over their subsets that actually use irregular choices; the logarithmic cost is $`O_{\beta,\eta}(R)`$. Successively summing the child weights now bounds the full number of histories, since the ratio of the final and initial potential has an absolute lower bound $`e^{-BA}`$. For $`\beta`$ sufficiently near one, $`L_{\beta,\eta,M}\ge1`$. This yields

```math
 \begin{split}
 \ln C_b(W;t)&\le m\ln L_{\beta,\eta,M}
              +O_{\beta,\eta,M}(1+R\ln(2+b)),
 \\ \ln Z(W)&\le m\ln L_{\beta,\eta,M}
              +O_{\beta,\eta,M}(1+R\ln(2+R)).
 \end{split}
```

On a single constant-sign run the first error is $`O_{\beta,\eta,M}(1)`$ uniformly in $`b`$. Take widths to infinity first. At fixed $`\eta,M`$ then take $`H\to0`$, using $`q/H\to1`$. Finally let $`M`$ tend to infinity through the indicated integers and $`\eta\downarrow0`$, giving $`1/e`$.

## Fewer than one color per reciprocal log radix

For a dense mask $`m=n-o(n)`$ in an interval of $`n`$ sites and $`R=o(n)`$, suppose $`bH\to u`$ with $`0<u<1`$. The sharper upper bound in the same successive limits is

```math
 \limsup H(\max_t C_b(W;t))^{1/m}\le u e^{-u}.
```

Use the positive fractional Dickman convolution density $`\rho_\theta`$ with any fixed parameter $`\theta>1`$. It equals $`z^{\theta-1}/\Gamma(\theta)`$ for $`0<z\le1`$, and it satisfies $`z\rho_\theta'(z)=(\theta-1)\rho_\theta(z)-\theta\rho_\theta(z-1)`$, setting it to zero on nonpositive arguments. Its logarithm is continuously differentiable on $`z>0`$, including at one because $`\rho_\theta(0)=0`$. For $`z`$ large write $`\xi(z)>0`$ for the positive solution of $`e^{\xi}=1+(z/\theta)\xi`$. The fixed-parameter saddle-point estimate gives

```math
 \ln\frac{\rho_\theta(z-1)}{\rho_\theta(z)}
   =\xi(z)+O_\theta(1/z),\qquad
 -(\ln\rho_\theta)'(z)=\xi(z)+O_\theta((\ln z)/z).
```

For the first identity, the exponent in the saddle formula is $`-z\xi+\theta I(\xi)`$ with $`I(s)=\int_0^1(e^{sv}-1)\,dv/v`$ and $`\theta I'(\xi)=z`$. Its derivative is $`-\xi`$. The logarithmic derivative of $`I''(\xi)`$ is $`O(1/z)`$ because $`I'''/I''\le1`$ and $`\xi'(z)=O(1/z)`$. The relative remainder in the saddle formula is $`O_\theta(1/z)`$. The differential equation now gives the second identity. [Tenenbaum and Wu, formulas (2-1) to (2-4)](https://tenenb.perso.math.cnrs.fr/PPP/Psi3.pdf#page=4)

Put $`\psi=\ln\rho_\theta`$. At a fixed large $`M`$ continue $`\psi`$ beyond $`M`$ by its tangent of slope $`-B=\psi'(M)`$. Denote the continued function by $`\psi_M`$. For $`0<\eta<1/2`$ use $`f(x)=\exp(\psi_M(x+\eta)-\psi_M(\eta))`$ and count a service as regular only for $`x\ge1`$. Let $`r(x)=f(x-1)/f(x)`$ on the regular range. There is a number $`c=c_{\theta,\eta,M}>0`$, with $`\lim_{\eta\downarrow0}\liminf_{M\to\infty}c=1`$, for which

```math
 x(\ln f)'(x)\le(\theta-1)-c\theta r(x)\quad (x\ge1),
 \qquad x(\ln f)'(x)\le\theta-1\quad(0\le x<1).
```

Below the splice use the delay equation and, on the regular range, $`x/(x+\eta)\ge1/(1+\eta)`$. Above the splice $`x\ge M-\eta`$. The log slope of the original density on $`[M-1,M]`$ is $`-B+o(1)`$ uniformly there as $`M\to\infty`$, by the displayed asymptotics. Hence throughout the upper range $`r(x)\le e^{B+o(1)}`$. Moreover $`\theta e^B/(MB)\to1`$. These estimates give the upper-range inequality with $`c=1-o(1)`$ there, decreased if necessary to at most $`1/(1+\eta)`$.

On $`[0,M+3]`$ the derivative of $`\ln f`$ is uniformly continuous. Past the splice it is constant. Thus simultaneous scaling by $`\beta=1+q`$ changes the log potential by at most $`q\sum_j x_j(\ln f)'(x_j)+o(1)`$ uniformly in the state as $`q\to0`$ at fixed $`M,\eta,\theta`$. Indeed the Taylor errors on this compact are bounded by $`q\sum_j x_j`$ times the modulus of continuity at $`O_M(q)`$, and $`q\sum_j x_j\le\beta`$. The service ratio relative to scaling all the coordinates is again at most $`e^{O_{M,\eta,\theta}(q)}r(x)`$. Maximizing $`S e^{-qc\theta S}`$ shows that the sum of regular outgoing weights is at most

```math
 \frac{\exp(q b(\theta-1)-1+o(1))}{qc\theta}.
```

A missing site has scaling cost at most $`\exp(qb(\theta-1)+o(1))`$. Their number is $`o(n)`$. Potential resets at run boundaries still have bounded cost at fixed source because the log slope of $`f`$ is bounded and $`f(0)=1`$. Irregular choices with $`x<1/2`$ are confined to a bounded number of bottom sites per run as before. A given label has at most one further choice with $`1/2\le x<1`$ per run, since after such a service its remaining target has the opposite sign for the rest of that run. Thus all irregular sites together number $`O_{\beta,b}(R)=o(n)`$. Indicating their positions and their labels costs $`o(n)`$ in the logarithm at each fixed source and palette, by the binomial estimate for choosing $`o(n)`$ sites.

Taking the successive limits bounds $`H(\max_t C_b)^{1/m}`$ from above by $`\exp((\theta-1)u-1)/\theta`$. Choosing $`\theta=1/u`$ gives $`u e^{-u}`$. At a Salem radix the palette lower bound below with $`s=b`$ gives the same value. In particular the limiting negative logarithm of the peak probability per occupied site is $`u`$ in this range.

## Sharpness of the largest atom for a Salem radix

At fixed Salem $`\beta`$ every binary endpoint on the first $`n`$ sites belongs to a set of size $`K_n\le C_\beta n^{d-2}e^{Hn}`$, by counting the order lattice in its archimedean boxes, where $`d`$ is the degree. A signed binary endpoint on any prescribed mask is in a translate of an ordinary binary sumset. Use only $`s\le b`$ labels. The last of the $`s`$ sums is determined by the total, so $`s^m`$ colorings have at most $`K_n^{s-1}`$ possible targets. Consequently the largest target multiplicity is at least $`s^m/K_n^{s-1}`$. Choose $`s=\min(b,\max(1,\lfloor1/H\rfloor))`$. If $`\liminf bH\ge1`$, then $`sH\to1`$. At $`m=n-o(n)`$ the lower bound per occupied site is at least $`s e^{-(s-1)H}`$ after taking the width limit. Multiplying by $`H`$ gives $`1/e`$ in the small-$`H`$ limit. [Lattice support and earlier color estimates](counting-colorings-of-one-signed-power-word-at-a-prescribed-target.md#the-leading-constant-at-a-salem-number)

At the original prime width $`n=\lfloor\log_2p\rfloor`$ every signed binary equality at a degree-one reduction agrees with the native equality for a fixed Salem source with $`H<\ln2`$ and sufficiently large $`p`$: a nonzero difference of two binary sums has nonzero absolute integral norm at most $`n^d e^{(n-1)H}<p`$. For two colorings of a fixed signed word, equality in each coordinate is of this binary-difference type. Hence the peak multiplicities and the primitive partition counts on the same mask transfer unchanged. The estimates concern a family of Salem radices approaching one, whose existence is open.
