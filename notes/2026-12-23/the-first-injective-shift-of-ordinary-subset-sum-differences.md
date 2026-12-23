# The first injective shift of ordinary subset sum differences

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$ and $x$ of order at least $n$. In $`\mathbb F_p`$ form

~~~math
        A_i=\sum_{j=0}^{i-1}\{0,x^j\},\qquad S_i=\ln|A_i|,\qquad
        D=(A_n-A_n)\cap x^{-n}(A_n-A_n).
~~~

Here $D$ is exactly the set of possible normalized middle states of two binary words of length $2n$ with equal sum. Indeed an element is a signed sum on the next $n$ powers starting at one and simultaneously a signed sum on the preceding $n$ negative powers. The signs of the latter can be reversed to give cancellation.

## A threshold in one prime cycle

Write $`s=S_n/n`$, $`b=\ln|D|`$. Assume along any sequence with $n\to\infty$ that

~~~math
                  s\sim\frac94\left(\frac{\ln\ln n}{\ln n}\right)^3 . \tag{1}
~~~

This is the scale of the known lower bound with its leading constant. We do not know if (1) can occur. The conclusions require no minimizing input and no restriction on $x$ beyond those stated above.

**Theorem.** We have $b=n^{1+o(1)}$, $`b=o(S_n)`$ and

~~~math
                b\sim 2S_n-S_{2n}.
~~~

For every nonnegative integer $l$ with $ls\le(\ln2-\eta)n$, where $`0<\eta<\ln2`$ is fixed,

~~~math
 \boxed{\begin{aligned}
   \ln|D+x^l D| &= b+\min(ls,b)+o(b),
   \\ \ln|D\cap x^l D| &=(b-ls)_++o(b).
 \end{aligned}}                                                        \tag{2}
~~~

For any fixed $\epsilon>0$, the map $(u,v)\mapsto u+x^l v$ on $D^2$ is injective throughout the part of this range where $ls\ge(1+\epsilon)b$. Consequently the first injective shift exists and satisfies

~~~math
 \boxed{\displaystyle
     \min\{l\ge1: |D+x^lD|=|D|^2\}
                 \sim\frac b s\sim n\frac{2S_n-S_{2n}}{S_n}.}         \tag{3}
~~~

In particular this first shift is $o(n)$, and it is $n^{1+o(1)}$. There is no earlier isolated exception even though injectivity is not assumed to be monotone.

For $r\ge1$ with $\ln(2r)=o(\ln n)$ and any ordered integers $`0\le l_1\le\cdots\le l_r`$ with $`l_r s\le(\ln2-\eta)n`$, we also have

~~~math
              \ln\left|\sum_{i=1}^r x^{l_i} D\right|
                    =b+\sum_{i=2}^r\min((l_i-l_{i-1})s,b)+o(rb).       \tag{4}
~~~

When all gaps times $s$ exceed $(1+\epsilon)b$, all ordered tuples of elements of $D$ give distinct sums. Also $`\ln|rD|=b+o(b)`$ even for the indicated growing $r$.

## The native count fixes the logarithmic size

The [simultaneous degree and measure bound (6)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound) supplies a nontorsion unit $\alpha$ whose minimal polynomial vanishes at $x$, with degree $d$ and log measure $H$ such that

~~~math
                     H\le s,\qquad d\ll ns/\ln(1/s).
~~~

In particular $d\ln n=o(n)$. By the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), $H\sim s$ and $\ln d\sim\ln n$. Indeed $d$ tends to infinity by finiteness at bounded degree and bounded measure. Taking $\ln d$ below any fixed fraction of $\ln n$ contradicts (1).

Use $F(L)$ for the native log count at $\alpha$ and put $B=\tfrac12 d\ln d$. For $L=n,2n$, $`F(L)=S_L`$. A nonzero value of a difference polynomial has nonzero integer norm of log modulus at most $d\ln(2n)+2nH=o(n)$, too small for divisibility by $p$.

By the [fourth-root lower bound (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-second-term-in-the-fourth-root-bound), for every integer

~~~math
       L\ge L_0=\frac{12^{-1/3}}6\,d H^{-4/3}\ln(1/H)
~~~

we have $F(L)\ge LH+(1-o(1))B$. Indeed $12^{-1/3} H^{-1/3}\ln(1/H)\sim\ln d$ by (1). Also $`L_0 H\sim B/3`$.

Take $`k=\lceil L_0/n\rceil`$. By concatenation

~~~math
         (1-o(1))B\le F(kn)-knH\le kn(s-H)=o(knH).
~~~

As $`knH\le nH+L_0H`$, this forces $B=o(nH)$, so $`L_0=o(n)`$. This step allows us to use the lower bound at the original length. In the other direction the [power basis count (4)](../2026-12-22/the-degree-price-of-a-first-drop-in-ordinary-binary-sums.md#counting-with-the-change-of-basis-retained) gives $F(L)\le LH+d(\ln L-\tfrac12\ln d+O(1))$ for $L\ge d$. Therefore

~~~math
      S_n=nH+B+o(B),\qquad S_{2n}=2nH+B+o(B).                         \tag{5}
~~~

Some value of $a+x^n a'$ with $`a,a'\in A_n`$ has at least $`\exp(2S_n-S_{2n})`$ representations. Subtract one fixed pair in this fiber. The second-coordinate differences are distinct and belong to $D$. Thus $b\ge B-o(B)$.

## The same set before and after reduction

Let $`D_\alpha`$ be defined like $D$ at $\alpha$. Every comparison of the two representations in the intersection is preserved by reduction, by the same norm test with coefficient one-norm at most $2n$ after clearing the negative exponents. Every element of $D$ therefore lifts, and distinct elements of $`D_\alpha`$ remain distinct. In fact all the partitions in (2)–(4) are preserved. Equality of two sums there uses a polynomial of degree at most $`l_r+2n`$ and coefficient one-norm at most $4rn$ after clearing negative powers, using $r=2$ for the tests involving just one delay. In the nonzero case the log norm is at most

~~~math
          d\ln(4rn)+(l_r+2n)H\le(\ln2-\eta)n+o(n)<\ln p.
~~~

The last bound uses $H\le s$ and $\ln(2r)=o(\ln n)$. The reductions give no new equalities.

Every $`y\in D_\alpha`$ has representatives on the positive and negative sides of the cut, each with coefficient modulus at most one and length $n$. Thus the [common ellipsoid estimate (7)](when-a-block-determines-both-endpoint-states.md#a-common-ellipsoid-from-the-discriminant) holds with parameter $n$ in place of $N$ and log product of the radii at most $B+o(B)$. The proof there only uses $H=o(1)$, $d\le n$, $\ln d\sim\ln n$ and the two representations. Norm packing gives $b\le B+o(B)$ and hence $b\sim B$. This proves the assertions about $b$ by (5).

Apply the [intersection and packing argument](when-a-block-determines-both-endpoint-states.md#counting-inside-stretched-and-intersected-ellipsoids) with $`D_\alpha`$ on both sides. It bounds the log of every fiber by $`(b-lH)_++o(b)`$ and gives injectivity above $(1+\epsilon)b/H$. The image has log size at most $b+lH+o(b)$ by the stretched ellipsoid, and at most $2b$ by counting pairs. The fiber bound gives the matching lower bound. The [iteration for many delays](when-a-block-determines-both-endpoint-states.md#adding-an-arbitrary-list-of-delays) applies verbatim, since the delay limit there was only needed to preserve the partitions on reduction. In all the truncated terms replacing $H$ by $s$ costs $o(b)$ per term uniformly in the delays. The margin in the injectivity assertion can be reduced by a fixed factor.

For the intersection in (2), the upper bound follows from the zero fiber and $D=-D$. For the lower bound let $C$ consist of the second entries in the large fiber used after (5). Then $`\ln|C|=b+o(b)`$ and $C-C\subseteq D$. Since $C$ lies in a translate of $D$, the map $(u,v)\mapsto u+x^lv$ on $C^2$ has some fiber of log size at least $b-ls-o(b)$ whenever $ls\le b$. Subtract a fixed pair in this fiber. All first-coordinate differences are distinct and belong to $D\cap x^lD$. This proves the lower bound for the intersection itself.

Finally $b/s=o(n)$ and $\ln(b/s)\sim\ln n$. All shifts below $(1-\epsilon)b/s$ have a nontrivial intersection in (2) and hence a collision on $D^2$, while the first integer at or above $(1+\epsilon)b/s$ has injectivity. This proves (3).

For the intersection over **every** delay through $l$ at once, see [the common orbit estimate (3)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#no-assumed-speed-of-decay). A weaker version there assumes only $s\to0$.

The theorem describes what a sequence at the leading constant would have to do entirely inside its prime cycles. It leaves open whether such sequences exist and whether slower decay to zero is possible.
