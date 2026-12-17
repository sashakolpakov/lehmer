# How rare a block with many equal binary sums can be

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y_n(x)`$ count the distinct subset sums of $`1,x,\ldots,x^{n-1}`$ and put $`g=(\ln Y_n(x))/n`$. Choose an arithmetic progression of $`m`$ integer exponents of nonzero stride and span at most $`Cn`$, with $`C>0`$ fixed. Sample $`q`$ of its sites uniformly without replacement, where $`2\le q\le m`$. For the sampled set $`B`$ define

~~~math
 F_x(B)=\max_{y\in\mathbb F_p}
       \#\left\{I\subseteq B:\sum_{i\in I}x^i=y\right\}.
~~~

Fix $`0<a<1`$ and let $`\eta=\Pr(F_x(B)\ge 2^{a q})`$. Along any sequence with $`p\to\infty`$, $`q\to\infty`$, and $`\eta>0`$, suppose

~~~math
 \limsup \frac{\ln(1/\eta)}{q\ln q}\le A<\infty .
~~~

Then

~~~math
 \liminf g\left(\frac{\ln q}{\ln\ln q}\right)^3
       \ \ge\ \frac{9}{4(1+A/a)^3}.                                    \tag{1}
~~~

In particular the constant $`9/4`$ holds when $`\ln(1/\eta)=o(q\ln q)`$, including when only an $`e^{-O(q)}`$ fraction of blocks have such a fiber. The maximizing endpoint can vary from block to block. A block with at most $`2^{(1-a)q}`$ distinct sums satisfies the fiber condition by counting its $`2^q`$ words. The earlier pair-incidence argument gave the constant $`9/4`$ for a fixed positive occurrence probability under the weaker sampling assumption of equal pair inclusion probabilities. [Pair-incidence bound](how-many-blocks-of-powers-can-lose-binary-choices.md)

## A finite bound from the dimension of a span

Let $`z\ne0`$ be algebraic of degree $`D`$. Choose $`q`$ of $`1,z,\ldots,z^{m-1}`$ uniformly without replacement, keeping the sites distinguished. For $`1\le s<q`$, put $`r=q-s`$ and $`K=\lceil m/D\rceil`$. The probability $`u`$ that the sampled powers have rational rank at most $`r`$ satisfies

~~~math
 u\le \binom qs
       \frac{\binom{(K-1)r}{s}}{\binom{m-r}{s}}.                         \tag{2}
~~~

Here $`\binom Ns=0`$ for $`N<s`$. If $`u\ge\eta>0`$, then

~~~math
             D\le r\left(\frac rs+
                           \binom qs^{1/s}\eta^{-1/s}\right).             \tag{3}
~~~

To prove (2), order the sampled sites uniformly. When their rank is at most $`r`$, some choice of $`r`$ of the positions spans all $`q`$ powers. Fix these positions and expose their entries. Pad the list of powers to length $`KD`$. Each consecutive block of $`D`$ starting at a multiple of $`D`$ is a basis of $`\mathbb Q(z)`$ over $`\mathbb Q`$, because multiplication by any power of $`z`$ is invertible. The span of the exposed entries contains at most $`r`$ sites from each basis. Removing the $`r`$ exposed sites leaves at most $`(K-1)r`$ eligible sites among $`m-r`$. The conditional probability that all $`s`$ other sites land there is at most the binomial ratio in (2). Take the union over the $`\binom qs`$ choices.

For (3), write $`b=\binom qs^{1/s}\eta^{-1/s}`$. Positive probability in (2) forces $`s\le(K-1)r<mr/D`$. We also have $`D\le mrb/(m-r)`$. Indeed, the conditional probability in the proof is at most $`((K-1)r/(m-r))^s`$, using successive draws without replacement when the indicated ratio is at most one and the trivial probability bound otherwise. If $`m\le r+sb`$ use $`D<mr/s`$. If $`m>r+sb`$ use the second inequality and the fact that $`m/(m-r)`$ decreases in $`m`$. Both give (3).

On any sampled block of rank $`j`$ a single binary fiber has at most $`2^{q-j}`$ words. Fix the bits outside a basis of the sampled span. The endpoint then determines the bits on that basis uniquely. Thus a fiber of size at least $`2^{aq}`$ implies $`q-j\ge s`$ with $`s=\lceil aq\rceil`$, since $`q-j`$ is an integer.

## Transfer to the prime and proof of (1)

It suffices to consider any subsequence along which the scaled expression on the left of (1) is bounded. Then $`g\to0`$ and $`g\ln q\to0`$. The all-prime inverse estimate supplies a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, degree $`d\ll ng/\ln(1/g)`$, and $`H=\ln M(P)\le g+O(e^{-c/g})`$ for an absolute $`c>0`$. Thus $`d\ln q+CnH=o(n)<\ln p`$ eventually. [All-prime inverse estimate, (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Let $`\alpha`$ be a complex root of $`P`$. Every binary equality on any sampled block holds at $`\alpha`$ as well. After shifting exponents, its signed difference polynomial has degree at most $`Cn`$ and coefficient one-norm at most $`q`$. If it is nonzero, its resultant with $`P`$ is divisible by $`p`$ and has absolute value at most $`q^d e^{CnH}<p`$, so the resultant vanishes. Equalities at $`\alpha`$ descend by polynomial divisibility. Reversing the progression if necessary and dividing by its starting power identifies its binary partition with that of $`1,z,\ldots,z^{m-1}`$ on the corresponding sites, where $`z=\alpha^{|h|}`$ and $`h`$ is the stride.

Apply (3) to $`D=[\mathbb Q(z):\mathbb Q]`$, $`s=\lceil aq\rceil`$, and $`r=q-s`$. Eventually $`s<q`$. Since $`\binom qs\le 2^q`$ and $`\eta^{-1/s}\le q^{A/a+o(1)}`$, this gives $`D\le q^{1+A/a+o(1)}`$.

The unit $`\beta=N_{\mathbb Q(\alpha)/\mathbb Q(z)}(\alpha)`$ has degree at most $`D`$ and satisfies $`\beta^{|h|}=z^{[\mathbb Q(\alpha):\mathbb Q(z)]}`$, so it has infinite multiplicative order. Multiplying the expanding factors of the conjugates gives $`\ln M(\beta)\le H`$. Its degree tends to infinity as $`H\to0`$ by finiteness at bounded degree and bounded measure. Louboutin's lower bound and eventual monotonic decrease of $`(\ln\ln t/\ln t)^3`$ give

~~~math
       H\ge (9/4-o(1))
                      \left(\frac{\ln\ln D}{\ln D}\right)^3.
~~~

Inserting the upper bound for $`D`$ and $`H\le(1+o(1))g`$ proves (1). To apply this estimate to unrestricted multipliers one still needs a lower bound for the frequency of blocks with a large fiber. [Louboutin's asymptotic estimate as stated by Voutier, p. 2](https://arxiv.org/pdf/1211.3110#page=2)
