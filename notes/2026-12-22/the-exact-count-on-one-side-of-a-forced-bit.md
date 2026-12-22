# The exact count on one side of a forced bit

Use a list $`y_i=T^iy_0`$ for $`0\le i<n`$, with $T$ an automorphism of an abelian group and $`y_0\ne0`$. In the prime cycle take $`y_i=x^i`$. Select each position in $[1,n)$ independently with probability $`0<q<1`$. Given the mask $A$, let $`X_A`$ be a sum of a fair subset of the selected positions, of conditional law $`\mu_A`$. For an independent fair bit $B$ put

~~~math
   e=\mathsf H_2(B\mid A,X_A+B y_0), \qquad
   d_j=\mathbb E_A\|\mu_A-\tau_{y_j}\mu_A\|_{\rm TV}.
~~~

Conditional entropies are in bits. The target $j$ is eligible for sampling when $j>0$. Total variation ranges from zero to one.

## A binomial lower bound

Let $m=\min(j,n-1-j)$ and $`K\sim\mathop{\mathrm{Bin}}(m,q)`$. Set $`p_k=\Pr(K=k)`$, $`F_{<k}=\Pr(K<k)`$. For every $`0\le j<n`$,

~~~math
 \boxed{\displaystyle
     d_j\ \ge\ \sum_{k=0}^m\big((1-q)(1-e)p_k-eF_{\lt k}\big)_+.}        \tag{1}
~~~

Equivalently the right side is the maximum over $-1\le k\le m$ of

~~~math
       (1-q)(1-e)\Pr(K\le k)-e\,\mathbb E(k-K)_+.
~~~

Indeed $`F_{<k}/p_k`$ is nondecreasing by log concavity of $`p_k`$, writing the ratio as a sum of successive backward products. The bound improves the [geometric thinning estimate](geometric-thinning-at-a-single-translation.md#one-index-on-the-original-word) deep in the tail. Its exponential rate and power of the scale agree with those of the [conditional Brownian prediction](the-critical-translation-profile-from-a-brownian-maximum.md#explicit-form-of-the-curve).

## Sliding the point where the rate changes

Temporarily write $l=j$, $b=n-1-j$. Consider the experiment forcing a fresh bit at $j$, with no other bit at that position. Retain the $l$ sites on the left independently at rate $u$, the $b$ sites on the right independently at rate $q$. Let $U(u,q)$ be the conditional entropy of the forced bit given the mask and the sum.

On the same list define two other experiments. Force a bit at the **right** endpoint or the **left** endpoint, and in either case retain the first $l$ of the remaining sites at $u$ and the last $b$ at $q$. Denote the corresponding conditional entropies by $R(u,q)$ and $L(u,q)$. Then

~~~math
         \boxed{\displaystyle
             (q-u)U(u,q)=qR(u,q)-uL(u,q).}                          \tag{2}
~~~

For a list of rates, write $G$ for the conditional entropy of all selected bits given the mask and sum. It is the sum of the rates minus the mean entropy of the sum given the mask. Increasing a site's retention probability by $v$ increases $G$ by $v$ times the conditional entropy of that bit when forced. This follows by conditioning on its inclusion and using the chain rule.

Compare $G$ with $l$ rates $u$ followed by $b+1$ rates $q$ against $G$ with $l+1$ rates $u$ followed by $b$ rates $q$. Changing just site $j$ gives the left side of (2). Obtain the two lists instead from the same shorter list by appending rate $q$ on the right or prepending rate $u$ on the left. The shorter lists have the same $G$ under translation by one, proving the right side.

With a common rate, the endpoint entropies are equal, by (2) or by removing one end. Both are $e$. Thus for $`0\le u<q`$,

~~~math
                 U(u,q)\le \frac{q e}{q-u}.                         \tag{3}
~~~

This uses $R(u,q)\le e$ by monotonicity under independent addition. The argument applies with the sides reversed by using $T^{-1}$. In particular there is no symmetry assumption on the roots of any polynomial.

## Coefficients instead of a change of measure

Reverse the list if necessary in the forced experiment so $l=m$. Let $`U_k,R_k,L_k`$ be the three entropies when the $m$ sites formerly at rate $u$ are a uniform $k$-set. They are all nondecreasing in $k$ by coupling nested masks. For instance $U(u,q)$ is the average of $`U_k`$ under the binomial weights of parameter $u$.

Substitute $u=z/(1+z)$ in (2) and multiply by $(1+z)^{m+1}$. The resulting polynomial identity is

~~~math
 (q-(1-q)z)\sum_k\binom mk U_k z^k
    =q(1+z)\sum_k\binom mk R_k z^k-z\sum_k\binom mk L_k z^k .
~~~

Compare coefficients through degree $k$, multiplying the coefficient at degree $i$ by $(q/(1-q))^i$. The left side telescopes. After normalizing,

~~~math
   \boxed{\displaystyle
    (1-q)p_k U_k=(1-q)p_k R_k+
                         \sum_{i\lt k}p_i(R_i-L_i).}                   \tag{4}
~~~

The weight $`1_{\{i<k\}}+(1-q)1_{\{i=k\}}`$ is nonincreasing in $i$. Its covariance with $`R_i`$ under $`p_i`$ is nonpositive. Since $`\sum p_i R_i=e`$, dropping the nonnegative $`L_i`$ terms gives

~~~math
             (1-q)p_k U_k\le e\big((1-q)p_k+F_{\lt k}\big).
~~~

The variation for the forced experiment is at least the information in bits $`1-U_k`$, by the binary entropy chord. In the original experiment condition on omission of $j$ and add noise at zero if missing. These operations give $`d_j\ge(1-q)(1-U(q,q))`$ since adding independent noise only reduces variation. This is also true at $j=0$. Use $`1-U_k\ge0`$ separately at each $k$ to obtain (1).

For instance $`F_{<k}/p_k\le k(1-q)/(mq-k)`$ when $`k<mq`$, by a geometric series. Thus under the fixed count $`k<mq`$ the information is at least

~~~math
                 1-U_k\ge 1-\frac{mq e}{mq-k}.                      \tag{5}
~~~

## The critical scale

Use natural logarithms below. Put

~~~math
                       s=\frac{mq e^2}{1-q}.
~~~

Let $q,e\to0$. If $`s\to s_0\in[0,\infty)`$, then

~~~math
   \liminf d_j\ge
       \mathcal B(s_0)=\int_{\mathbb R}
                    (\phi(z)-\sqrt{s_0}\,\Phi(z))_+\,dz,             \tag{6}
~~~

where $\phi,\Phi$ are the standard normal density and distribution function. If $mq$ remains bounded, $`s_0=0`$ and (1) on every fixed initial segment gives one in the limit by tightness. Otherwise along $mq\to\infty$ use the second expression in (1) with $k=\lfloor mq+z\sqrt{mq(1-q)}\rfloor$. The central limit theorem and uniform integrability of the normalized counts give

~~~math
          \Phi(z)-\sqrt{s_0}\big(z\Phi(z)+\phi(z)\big).
~~~

Maximize over $z$. The derivative changes sign at most once, since $`\Phi(z)/\phi(z)=\int_0^\infty\exp(zt-t^2/2)\,dt`$ is increasing. This proves (6), also for subsequences on which $mq$ oscillates.

As $s\to\infty$,

~~~math
              \mathcal B(s)\sim
                       \exp(1)\frac{\phi(\sqrt s)}{s^{3/2}}.          \tag{7}
~~~

Indeed with $A=\sqrt s$ the maximizing $z$ solves $\Phi(z)/\phi(z)=1/A$. By integration by parts, $\Phi(-x)/\phi(x)=x^{-1}-x^{-3}+3x^{-5}+O(x^{-7})$ as $x\to\infty$. Inverting gives $z=-A+1/A-1/A^3+O(A^{-5})$. The maximum is $\phi(z)(1/A-z-A)$, giving (7).

## A joint limit in the tail

For $`0<v,q<1`$ write $D(v\Vert q)=v\ln(v/q)+(1-v)\ln((1-v)/(1-q))$. For **any** joint rates $e,q\to0$ and $s\to\infty$,

~~~math
    \boxed{\displaystyle
        d_j\ \ge\ \frac{\exp(1)-o(1)}{\sqrt{2\pi}\,s^{3/2}}
                      \exp\big(-mD(q(1-e)\Vert q)\big).}             \tag{8}
~~~

In particular $`\ln(1/d_j)\le(1/2+o(1))s`$, since Taylor expansion gives $mD(q(1-e)\Vert q)=(s/2)(1+O(e))$. Keeping the relative entropy in (8) matters when $se$ is large.

Put $\mu=mq$ and for each $k$ set $t=e(k-\mu(1-e))/(1-q)$. Work uniformly on any fixed bounded interval of $t$. Here $k\sim\mu$, $`k<\mu`$, and

~~~math
   r=\frac{k(1-q)}{(m-k)q},\qquad
     1-r=\frac{\mu-k}{(m-k)q}\sim e.
~~~

We need one correction to the geometric series in (5). In fact,

~~~math
 \frac{F_{\lt k}}{p_k}
    =\frac{r}{1-r}
       -\frac{r^2/k+r/(m-k)}{(1-r)^3}
       +O\left(\frac1{k^2(1-r)^5}\right).                           \tag{9}
~~~

For $1\le h\le k$ the ratio $`p_{k-h}/p_k`$ is $r^h$ times

~~~math
     \prod_{i=0}^{h-1}
        \frac{1-i/k}{1+(i+1)/(m-k)}
       =1-\frac{h(h-1)}{2k}
          -\frac{h(h+1)}{2(m-k)}+O(h^4/k^2).
~~~

Indeed for factors $`1-a_i\in[0,1]`$ the error after subtracting $`\sum a_i`$ from one is at most $`(\sum a_i)^2/2`$. Expanding the denominators in each $`a_i`$ adds $O(h^3/k^2)$ since $m-k\ge k$ eventually. With the product set to zero the error estimate holds also for $h>k$. Summing the geometric moments proves (9).

The first term of (9) gives

~~~math
     1-e-\frac{e}{1-q}\frac r{1-r}
          = 1-\frac{\mu e}{\mu-k}
          = -t/s+O(1/s^2).
~~~

The correction after multiplication by $e/(1-q)$ contributes $(1+o(1))/s$, and the error is $O(1/s^2)$. Thus the signed summand in (1) is $`(1-q)p_k(1-t+o(1))/s`$. By Stirling's formula,

~~~math
      p_k=\frac{\exp(-mD(q(1-e)\Vert q)+t+o(1))}
                       {\sqrt{2\pi\mu}} .
~~~

For this last step the derivative of $mD(k/m\Vert q)$ with respect to $k$ at $\mu(1-e)$ is $-e/(1-q)+O(e^2)$, and the second derivative is $O(1/\mu)$ throughout the window. The quadratic error is $O(1/s)$. All these errors are uniform on the chosen interval.

Take just $-M\le t\le1$ in (1). The mesh is $e/(1-q)$, so after multiplication by $\sqrt{2\pi}s^{3/2}\exp(mD(q(1-e)\Vert q))$ the lower limit is at least $`\int_{-M}^1(1-t)\exp(t)\,dt`$. Send $M$ to infinity to get (8).

## What this excludes

When $`q,e,d_j`$ tend to zero the same-word position must satisfy

~~~math
             m\ \ge\ (2-o(1))\frac{\ln(1/d_j)}{q e^2}.
~~~

The proof needs no relation between the group size, the order and the word length. In the hypothetical real-conjugate regime of the [Brownian calculation](the-critical-translation-profile-from-a-brownian-maximum.md#explicit-form-of-the-curve), a diagonal sequence has $s\to\infty$, $se\to0$ and $`d_j\sim 4\phi(\sqrt s)/s^{3/2}`$. Indeed for each fixed positive integer scale in that result one may take the two parameters successively close enough for error $o(1)$ in the scale and vanishing relative error in the indicated tail, and then increase the integer. This comparison is conditional on the existence of those units. The joint lower bound (8) is unconditional. It neither proves existence nor gives the [positive margin independent of position](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice).
