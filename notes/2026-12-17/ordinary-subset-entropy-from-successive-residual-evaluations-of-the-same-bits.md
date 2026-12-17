# Ordinary subset entropy from successive residual evaluations of the same bits

Let $`T(u)=\sum_{i=0}^{n-1}u_i x^i`$ in $`\mathbb F_p`$, where $`x\ne0`$ and the bits $`u_i`$ are independent and fair. Write $`Y`$ for the number of endpoints and $`\mathsf H`$ for Shannon entropy in nats. Choose nonzero elements $`\beta_s`$ of finite fields of characteristics $`\ell_s`$, in any order $`s=1,\ldots,h`$. Assume that every signed difference between words with equal endpoint vanishes at each $`\beta_s`$ in its own field. This can be checked by taking the gcd of those differences modulo each $`\ell_s`$. Roots of reductions of a common integral divisor also qualify. Each observation $`Z_s=\sum_i u_i\beta_s^i`$ is then a function of $`T(u)`$. Distinct observations may use different characteristics or different factors in one characteristic. [Binary fibers and common divisors](ordinary-subset-growth-from-the-total-degree-of-cyclotomic-completions.md#from-the-rational-gcd-to-every-binary-fiber)

For stage $`s`$, choose a polynomial $`B_s=\sum_{i\in P_s}T^i-\sum_{i\in N_s}T^i`$ with disjoint sets $`P_s,N_s`$ of nonnegative exponents and $`w_s=|P_s|+|N_s|\ge1`$. Require $`B_s(\beta_s)\ne0`$. Choose nonnegative shifts $`J_s`$ such that the copies $`j+(P_s\cup N_s)`$, $`j\in J_s`$, are pairwise disjoint subsets of the word. Sites may be reused freely at subsequent stages. Using fresh independent fair bits $`\epsilon_j`$ to specify the following finite-field distributions, put

~~~math
 \begin{aligned}
 E_s &=\mathsf H\left(\sum_{j\in J_s}\epsilon_j\beta_s^j\right),
 \\ D_s &=\mathsf H\left(\left(B_s(\beta_i)
                  \sum_{j\in J_s}\epsilon_j\beta_i^j\right)_{i\lt s}\right).
 \end{aligned}
~~~

In the vector defining $`D_s`$ use the same bits for every coordinate. If $`B_s`$ vanishes at the earlier observations then $`D_s=0`$.

**Theorem.** With $`(v)_+=\max(v,0)`$,

~~~math
  \ln Y\ \ge\ \mathsf H(T(u))\ \ge
                \sum_{s=1}^h\big(2^{1-w_s}E_s-D_s\big)_+.            \tag{1}
~~~

The right side uses entropy of binary sums on the actual sets of shifts. In particular, any lower bound on $`E_s`$ by collision entropy, computed in the one field at that stage, may be substituted.

## Entropy gained at one evaluation

Fix $`s`$. Reveal every bit outside its chosen copies. Inside each copy reveal the exact pattern except that the indicator of $`P_s`$ and the indicator of $`N_s`$ receive the same label. Denote all this information by $`C`$. A copy with the shared label leaves two equally probable orientations, whose contribution to $`Z_s`$ differs by $`\beta_s^j B_s(\beta_s)`$. The set $`A\subset J_s`$ of these copies includes each shift independently with probability $`\rho=2^{1-w_s}`$. Conditional on $`C`$ their orientations are independent. Thus $`\mathsf H(Z_s\mid C)`$ is the mean over $`A`$ of

~~~math
                f(A)=\mathsf H\left(\sum_{j\in A}\epsilon_j\beta_s^j\right).
~~~

This set function is increasing and submodular. Writing $`X_j=\epsilon_j\beta_s^j`$ and $`S_A=\sum_{i\in A}X_i`$, the gain from adjoining $`j`$ is the mutual information $`I(X_j;S_A+X_j)`$. Adding another independent summand to the observed sum can only decrease this information. Sum the increments of $`f(A)`$ in a fixed order. The expected increment from each position is at least $`\rho`$ times its increment when all earlier positions in $`J_s`$ are present. It follows that $`\mathsf H(Z_s\mid C)\ge\rho E_s`$.

For the earlier observations $`Z_{\lt s}=(Z_i)_{i\lt s}`$, their conditional vector is a translate of its orientation sum on $`A`$. Adding the independent orientations on $`J_s\setminus A`$ cannot decrease entropy, so $`\mathsf H(Z_{\lt s}\mid C)\le D_s`$. The chain rule gives

~~~math
 \mathsf H(Z_s\mid Z_{\lt s})
   \ge \mathsf H(Z_s\mid C,Z_{\lt s})
   \ge \mathsf H(Z_s\mid C)-\mathsf H(Z_{\lt s}\mid C).
~~~

Taking the positive part and summing these chain-rule increments proves (1). Each term uses its own conditioning information $`C`$. This permits the overlap of sites between stages.

## A sufficient condition using degrees alone

Suppose every $`B_s`$ vanishes at all earlier observations. Translate its least exponent to zero and let $`L_s`$ be its span, with $`L_s<n`$. Put $`d_s=[\mathbb F_{\ell_s}(\beta_s):\mathbb F_{\ell_s}]`$ and $`b_s=\min(d_s,n-L_s)`$. The first $`b_s`$ powers of $`\beta_s`$ are linearly independent over the prime field. Among the first $`b_s`$ possible shifts, one can pack at least $`b_s/(1+w_s(w_s-1))`$ disjoint copies since each selected shift conflicts with at most $`w_s(w_s-1)`$ others by the list of nonzero exponent differences. On these shifts $`E_s=|J_s|\ln2`$. Consequently

~~~math
 \frac{\ln Y}{n}\ge\frac{\mathsf H(T(u))}{n}
       \ge\frac{\ln2}{n}\sum_s
                \frac{2^{1-w_s}\min(d_s,n-L_s)}{1+w_s(w_s-1)}.       \tag{2}
~~~

For example, bounded weights, $`L_s\le(1-\delta)n`$, $`d_s\le n`$ and $`\sum_s d_s\ge c n`$ for fixed $`c,\delta>0`$ give an absolute positive growth rate for that class depending only on the stated constants. Each individual degree can be smaller than a fixed fraction of $`n`$. The conditions involve only finite-field evaluations of signed polynomials on the available sites. [Disjoint exchanges within a single prime fiber](conditional-lane-sums-from-disjoint-exchanges-in-one-prime-fiber.md)

## Two fields using the same four sites

Take $`p=251`$, $`x=118`$, and the natural width $`n=8`$. The polynomial $`P=T^2-T-1`$ vanishes at $`x`$. Every signed word of width eight vanishing at $`x`$ also vanishes at the golden ratio $`\phi`$. Indeed its norm at $`\phi`$ is divisible by $`251`$. Its absolute value is bounded by the product of the two geometric sums at the real conjugates, which is less than $`(\phi^9-\phi)\phi^2=87\phi+54<251`$. The prime has genuine collisions, including $`x^2=x+1`$.

Use a root $`\beta_1`$ of $`T^2+T+1`$ in $`\mathbb F_4`$, and $`\beta_2=3`$ in $`\mathbb F_5`$. Both are roots of the reductions of $`P`$. Keep only sites $`0,1,3,4`$ active. Adding the other independent bits cannot decrease endpoint entropy. At stage one use $`B_1=1`$ and $`J_1=\{0,1\}`$. The two powers form a binary basis of $`\mathbb F_4`$, giving $`2\ln2`$. At stage two take $`B_2=T^3-1`$ and again $`J_2=\{0,1\}`$. The pairs are $`\{0,3\},\{1,4\}`$. Since $`\beta_1^3=1`$ and $`\beta_2^3=2`$, this stage has $`D_2=0`$. The four subset sums of $`1,3`$ are distinct in $`\mathbb F_5`$, giving $`E_2=2\ln2`$. Formula (1) gives at least $`3\ln2`$ of entropy on these four sites. This exceeds the individual field capacities $`\ln4`$ and $`\ln5`$. Both sites used at stage one participate again at stage two.

The first evaluation records the two pair parities in the basis $`1,\beta_1`$. For either pair the second evaluation before its shift takes values $`\{0,3\}`$ at even parity and $`\{1,2\}`$ at odd parity. Combining the first pair with three times the second gives conditional support sizes $`4,3,3,4`$ for the four parity choices. Thus there are exactly fourteen joint readings among these sixteen words. The theorem supplies an exponential bound for the classes in (1) and (2). Proving sufficient cumulative entropy for every eligible multiplier remains open.
