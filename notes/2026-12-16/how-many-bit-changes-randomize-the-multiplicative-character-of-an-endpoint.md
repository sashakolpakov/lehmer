# How many bit changes randomize the multiplicative character of an endpoint

Write $n=\lceil\log_2p\rceil$, and let $x$ have multiplicative order at least $n$ in $\mathbb F_p^\times$. For a fair binary word $w$ put $S(w)=\sum_{i=0}^{n-1}w_i x^i$ and $Y=|\{S(w)\}|$. Let $u$ be the negative logarithm of the collision probability of two independent endpoints, both conditioned to be nonzero. Fix $A>30$ and suppose a nonzero integer polynomial of degree at most $n/(\log n)^A$ and coefficient magnitudes at most $n$ vanishes at $x$ modulo $p$.

The following statements hold simultaneously for every such $x$ with $Y\le e^{n/55}$ at large primes in a density-one set. Put

~~~math
 L=\left\lfloor\frac{u}{100\log(en/u)}\right\rfloor,\qquad
 \delta=\frac{\varphi(p-1)}{p-1}.
~~~

* Among one-bit flips of a uniform word at a uniformly chosen position, a fraction at least $(1-o(1))L/n$ join nonzero endpoints of opposite quadratic character. Equivalently, on at least this fraction of the directed edges that add a previously absent bit, the quotient $(S(w)+x^i)/S(w)$ is a quadratic nonresidue. Each unoriented edge has exactly one such orientation.
* Form $w'$ by flipping each bit independently with probability $t/n$, where $0\le t\le n/2$. If $t\ge 2(n/L)\log\log n$, then for a $1-o(1)$ proportion of starting words $w$, the conditional probability that $S(w')$ is primitive is $(1+o(1))\delta$. The proportion of pairs with **distinct primitive** endpoints is $(1+o(1))\delta^2$.
* If $t\ge 3(n/L)\log n$, then for a $1-o(1)$ proportion of starting words, **simultaneously for every** $c\in\mathbb F_p^\times$, the conditional probability that $cS(w')$ is primitive is $(1+o(1))\delta$. Taking $c=1/S(w)$ when $S(w)\ne0$ gives a primitive multiplicative ratio at the predicted frequency. The ordinary endpoints in the Hamming ball of radius $\lceil 2t\rceil$ around the same word meet every multiplicative translate of the primitive roots.

For a fixed nontorsion unit of sufficiently small positive log Mahler measure, its scalar reductions satisfy the hypotheses for all sufficiently large reducing primes, and $L\gg_\alpha n$. Thus the second and third tests at those reductions require only $O_\alpha(\log\log n)$ and $O_\alpha(\log n)$ expected changes. All estimates above are uniform for the varying sources allowed by the stated short relation. The complementary case of a violation of any of these necessary small-support bounds gives $Y>e^{n/55}$ on the original list. Positive uniform growth for the multipliers passing every test remains open.

## Cancellation after prescribing bits

Use the [varying-source moment proof](multiplicative-character-cancellation-on-the-original-binary-endpoints.md#an-exponential-lower-bound-at-the-original-multiplier-from-one-character). It attaches a nontorsion algebraic unit to $x$ with $H=\log M<0.019$ and degree $d\le n/(\log n)^A$. Its full partition into equal endpoints, including zero, reduces bijectively. Put $b=\log2$, $k=\lfloor2b/H\rfloor$. With errors uniform in this family, that proof gives

~~~math
 u\gg n/\log^3(2n),\qquad u\le\log Y\le n/55,\qquad
 ku/n\ge (2b-H)(1-H)-o(1).
~~~

For one source on the dyad prescribe any $j\le L$ bits. The collision probability of the free bits before deleting zero is at most $2^j$ times the original unconditioned collision probability: two full words which match on the prescribed positions and collide on the free ones have equal endpoints. Every prescription translates the same free distribution. The original unconditioned collision probability is at most $3e^{-u}$, by comparing the zero mass to two off-zero translates at one free bit. In particular the zero probability at each prescription is $o(1)$ and the conditioned squared mass is at most $O(1)2^L e^{-u}$.

There are at most $(2en/L)^L\le\exp(0.03u)$ prescriptions. Indeed $v=\log(en/u)>5$, and $1+\log(200v)/v<3$ there. The fixed-endpoint embedding box and the ideal allocation and unit counts for the $k$ products are upper bounds for each conditioned subfamily too. Normalize each masked product's sieve inequality by $\exp(ku-kbL-O(k))$ before summing over all labels and prescriptions. This gives the following bound outside $o(2^n/n)$ primes on each dyad, for all the prescriptions at once:

~~~math
 \sum_{\chi\ne1}|\mathbb E(\chi(S)\mid\text{prescription}, S\ne0)|^{2k}
   \le\exp\big(1.2bn-ku+kbL+0.03n/55+o(n)\big).
~~~

Here the sieve and the product-allocation cost are at most $1.2bn+o(n)$ in the logarithm, using $3/A<\eta<1/10$ in the cited argument. The same Markov allowance absorbs the subexponential catalogue and $O(k)=o(n)$. In choosing the catalogue one can first restrict to native $u\le n/55$, a condition independent of the reducing prime. Since $L\le u/500$ and $(3/4-b/500)(2b-0.019)(1-0.019)>1.2b+0.03/55$, every conditional mean above is at most $e^{-u/8}$ in absolute value. This extends the masked estimate to a specified positive fraction of the bits at every fixed source. The Fourier argument below uses only these conditional means.

## Degrees in the Boolean cube

Give each multiplicative character the value zero at zero and put $F_\chi(w)=\chi(S(w))$. Use the orthonormal Walsh basis of products of the signs $(-1)^{w_i}$. For each index set $I$ of size at most $L$, the Walsh coefficient at $I$ is the average of the conditional means given the bits in $I$, multiplied by their respective signs. The unconditioned-in-zero means are also bounded by $e^{-u/8}$ for $\chi\ne1$. Consequently

~~~math
           \sum_{|I|\le L}|\widehat F_\chi(I)|^2\le e^{-u/5}.            \tag{1}
~~~

For a uniform single-position flip $w\mapsto w^{(i)}$, Parseval gives $\mathbb E|F_\chi(w)-F_\chi(w^{(i)})|^2=4\sum_I |I|\,|\widehat F_\chi(I)|^2/n$. Its lower bound is $(4L/n)(1-o(1))$ because $\|F_\chi\|_2^2=1-o(1)$. The chance that either endpoint is zero is $O(e^{-u/2})$, which is $o(L/n)$. Applying this to the quadratic character proves the first assertion.

Let $T$ denote averaging over the independent bit flips and $\rho=1-2t/n$. A Walsh function at $I$ is an eigenfunction with eigenvalue $\rho^{|I|}$. In particular for every nontrivial character,

~~~math
  |\mathbb E F_\chi(w)\overline{F_\chi(w')}|\le e^{-u/5}+\rho^L,
  \qquad \|TF_\chi\|_2\le e^{-u/10}+\rho^L.                            \tag{2}
~~~

The averaging in (2) is over the uniform starting word and its perturbation.

## Primitive endpoints and their multiplicative ratios

Let $f(w)$ indicate that $S(w)$ is primitive. We may impose $2^{\omega(p-1)}\le n^4$ on a density-one set, by the divisor-sum bound in the [character-cancellation proof](multiplicative-character-cancellation-on-the-original-binary-endpoints.md#an-exponential-lower-bound-at-the-original-multiplier-from-one-character). In particular $\delta\ge1/(1+\omega(p-1))\gg1/\log n$, since the $i$th smallest prime divisor is at least $i+1$. In the character expansion of the primitive-root indicator the coefficient of the principal character is $\delta$ and the sum of absolute coefficients is $\delta 2^{\omega(p-1)}$. The conditional zero probabilities are at most $\sqrt{3\cdot2^L e^{-u}}$ by the masked bound. Hence under every prescription the primitive probability differs from $\delta$ by at most $\delta e^{-u/9}$ for large $n$.

It follows that $\mathbb Ef=\delta(1+O(e^{-u/9}))$ and the sum of squared Walsh coefficients of $f$ at nonempty sets of size at most $L$ is at most $\delta^2 e^{-u/6}$. Its full squared mass is $\mathbb Ef$. Therefore

~~~math
 \|Tf-\mathbb Ef\|_2^2\ll \delta^2e^{-u/6}+\delta\rho^{2L},\qquad
 |\mathbb E f(w)f(w')-(\mathbb Ef)^2|\ll\delta^2e^{-u/6}+\delta\rho^L.
~~~

At the second threshold $\rho^L\le e^{-2tL/n}\le(\log n)^{-4}$. The first inequality gives relative convergence to $\delta$ for a $1-o(1)$ proportion of words by Chebyshev. The second yields the asserted joint probability before removing coincidences. To remove coincident nonzero endpoints, average the first estimate of (2) over nontrivial characters and include the principal one. Orthogonality then bounds their probability by $1/(p-1)+e^{-u/5}+\rho^L=o(\delta^2)$. No assumption on an individual fiber is needed here.

For the assertion uniform in $c$, expand $f_c(w)=\mathbf1_{cS(w)\text{ primitive}}$ in characters. Multiplication by $c$ changes each coefficient only by a phase. Thus the $L^2$ norm of $\sup_{c\ne0}|Tf_c-\delta|$ is at most

~~~math
       O\big(\delta e^{-u/4}
           +\delta\,2^{\omega(p-1)}(e^{-u/10}+\rho^L)\big).
~~~

The principal term is bounded using the $L^2$ contraction of $T$ on the indicator of the zero endpoint, whose expectation is at most $\sqrt3e^{-u/2}$. At the third threshold $\rho^L\le n^{-6}$, so the displayed bound is $o(\delta)$. Chebyshev gives the same set of typical starting words for every translate, including a translate selected from the starting word. Conditional on any starting word, the number of changes is binomial of mean $t$, so more than $2t$ changes have probability at most $e^{-t/3}=o(\delta)$ at this threshold. This proves the Hamming-ball assertion.
