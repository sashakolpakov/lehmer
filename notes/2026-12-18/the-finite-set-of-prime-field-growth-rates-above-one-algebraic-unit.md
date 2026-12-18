# The finite set of prime-field growth rates above one algebraic unit

Fix a nontorsion algebraic unit $\beta$ of Mahler measure $M(\beta)<2$ and write $f$ for its minimal polynomial. At $n=\lceil\log_2p\rceil$ let $Y_n(x)$ count the sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Among all solutions of $f(x^j)=0$ with $j=o(n)$ the set of possible limiting rates $n^{-1}\ln Y_n(x)$ is **finite and strictly positive**. Every rate on the list is attained with $j\to\infty$ on the same positive-density set of primes, at orders greater than $\sqrt p/(\ln p)^2$.

In $K=\mathbb Q(\beta)$ take the greatest common divisor $m$ of the free-unit coordinates of $\beta$ and let $w$ count the roots of unity in $K$. Put $C=mw$. Let $\mathcal B$ consist of all roots of $T^b-\beta$ for $b\mid C$. For each of these roots $\gamma$ put

~~~math
 s(\gamma)=\lim_{t\to\infty}\frac1t\ln
 \left|\left\{\sum_{i=0}^{t-1}\epsilon_i\gamma^i:\epsilon_i\in\{0,1\}\right\}\right|.
~~~

Subadditivity gives the limit. Every $\gamma$ has a conjugate of modulus greater than one. Choosing a stride $k$ with $|\gamma'|^k\ge2$ at that embedding gives distinct sums of the stride powers by dominance of the highest differing term. Hence $s(\gamma)\ge(\ln2)/k>0$. The exact set of prime-field accumulation values is $`\{s(\gamma):\gamma\in\mathcal B\}`$.

## Transfer at every prime and at the original width

Choose a monic irreducible factor of $f(T^j)$ vanishing at $x\bmod p$. Take a root $\alpha$ and conjugate it so that $\alpha^j=\beta$. The finite-root-level theorem gives

~~~math
 b=\gcd(j,C),\qquad k=j/b,\qquad
 \gamma=\alpha^k\in\mathcal B,\qquad [\mathbb Q(\alpha):\mathbb Q(\gamma)]=k .
~~~

Thus the marked factor is $R(T^k)$ for the minimal polynomial $R$ of $\gamma$, and $M(R)=M(R(T^k))\le M(f(T^j))=M(f)<2$. [Finite-root-level theorem](../2026-12-14/one-finite-root-level-for-all-binary-sums-above-a-center.md)

Write $v=n/k$. For $v$ sufficiently large in terms of $\beta$, every prime-field endpoint has at most

~~~math
                 \exp\big(C_\beta n\exp(-c_\beta n/j)\big)
~~~

distinct characteristic-zero endpoints at $\alpha$ above it. Indeed the full-degree fiber theorem for $R(T^k)$ gives a log loss per site $O_\gamma(v^{2t/d}(M(R)/2)^{2v/d})$, with $d=\deg R$ and $t$ the number of its conjugates of modulus one. Absorb the polynomial into the exponential, use $v\ge n/j$, and take the worst constants over the finite set $\mathcal B$. Equality at $\alpha$ implies equality at $x$. Thus this also bounds the loss in log support and in every Rényi entropy of nonnegative order for any given law on the words, by the logarithm of the displayed bound. [Full-degree fiber theorem](../2026-12-12/how-many-distinct-native-endpoints-can-merge-at-a-full-degree-radical.md)

At $\alpha$ the positions modulo $k$ give independent coordinates over $\mathbb Q(\gamma)$. The log support is a sum of $k$ log supports at $\gamma$ on words of length $\lfloor v\rfloor$ or $\lceil v\rceil$, with lengths summing to $n$. When $j=o(n)$ each length tends to infinity. Convergence of the per-site counts to $s(\gamma)$ is uniform over the finite set of choices. This proves that the distance of the prime-field rate from the asserted list tends to zero, allowing $p,j,x$ and the marked factor to vary.

## Positive growth throughout a linear range of powers

For any fixed nontorsion algebraic unit $\beta$ and $A>0$, even allowing $M(\beta)\ge2$, there is a $c_{\beta,A}>0$ such that $f(x^j)=0$ with $1\le j\le An$ forces the largest atom of the fair word to be at most $\exp(-c_{\beta,A}n)$ at every sufficiently large prime. To prove this, suppose its negative log divided by $n$ tends to zero. The all-order inverse theorem supplies a marked monic irreducible unit polynomial $Q$ of degree $o(n)$ and logarithmic measure $o(1)$. A nonzero resultant with $f(T^j)$ would be divisible by $p$, although its logarithmic absolute value is at most

~~~math
     (\deg Q)\ln\|f\|_1+j(\deg f)\ln M(Q)=o(n).
~~~

Hence $Q$ divides $f(T^j)$. The finite-root-level theorem puts its measure among $M(\gamma)$ with $\gamma\in\mathcal B$, a fixed finite list with every entry greater than one. This contradicts $\ln M(Q)\to0$ and proves the bound. [All-order inverse estimate, equation (3)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

## Realizing every rate on the same primes

Take a finite Galois extension $L/\mathbb Q$ containing all conjugates of all $\gamma\in\mathcal B$. Choose an odd prime $\ell$ unramified in $L$ that divides none of the free-unit contents of the finitely many $\gamma$ in their respective number fields. A positive-density set of primes splits completely in $L$ with $p\equiv-1\bmod\ell$. Indeed $L\cap\mathbb Q(\mu_\ell)=\mathbb Q$ since $\ell$ is totally ramified in the cyclotomic field and unramified in $L$. Apply Chebotarev to the identity and complex conjugation in the two factors. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

We can require every reduction of every $\gamma$ to have order greater than $\sqrt p/(\ln p)^2$. On $X<p\le2X$, a smaller or equal order forces $p$ to divide an integer resultant of a fixed minimal polynomial $R$ with $T^a-1$ for some $a\le\sqrt{2X}/(\ln X)^2$. These resultants are nonzero and their log absolute values are at most $a\ln M(R)+(\deg R)\ln2$. Summing up to the cutoff and dividing by $\ln X$ costs $O_\beta(X/(\ln X)^5)$ primes in the dyad, a density-zero exception over the finite list.

At a remaining prime let $k$ be the largest power of $\ell$ below or equal to $\sqrt n$. The map $x\mapsto x^k$ is a bijection of $\mathbb F_p^\times$ and preserves order since $\ell\nmid p-1$. For each $\gamma^b=\beta$ on the list reduce $\gamma$ to $z$ and take $x^k=z$. We have $f(x^{bk})=0$, $bk\to\infty$, and $bk=o(n)$. Also $R(T^k)$ is irreducible. Indeed take $\alpha^k=\gamma$ and let $e=[\mathbb Q(\alpha):\mathbb Q(\gamma)]\le k$. The relative norm is a unit whose $`k`$th power is $\gamma^e$. In the free unit group some coordinate of $\gamma$ is prime to $\ell$, forcing $k\mid e$. Hence $e=k$. Applying the full-degree estimate and the coordinate count gives $n^{-1}\ln Y_n(x)\to s(\gamma)$ on these same primes, for every $\gamma\in\mathcal B$. This proves attainment of the whole finite list.

These realizing primes meet the large-order requirement of the published finite-field formulation. That problem allows the algebraic unit defining the reductions to vary without bound. The finite list and its positive minimum here depend on the prescribed unit. [Breuillard and Varjú, definition of bad primes and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
