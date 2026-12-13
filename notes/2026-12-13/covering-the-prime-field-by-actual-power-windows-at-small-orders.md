# Covering the prime field by actual power windows at small orders

Put $n=\lceil\log_2 p\rceil$, $A_x=S_n(x)$ for the binary subset sums of the first $n$ powers of $x$, $Y_x=|A_x|$, and $s_x=\ln p/\ln Y_x$. Fix $0<\xi<1$. On a relative-density-one set of primes there is a single increasing list of disjoint width-$`n`$ windows, beginning at zero and ending before $p^\xi$, with the following property. For **every** multiplier of multiplicative order
```math
                  q\ge n(\ln n)^7 ,
```
the whole field is represented by the prefix of length at most
```math
         \lceil s_x\rceil+\lceil\log_2(2+s_x)\rceil+O_\xi(1).
         \tag{1}
```
All positions in the list are distinct even modulo each such order. Any covering family of windows at $x$ needs at least $\lceil s_x\rceil$ windows by counting its endpoint tuples. In particular the conclusion includes every $q>2n^2$ at large retained primes.

For some $\lambda=\lambda(\xi)>0$, the same **66** initial windows suffice simultaneously for every $n(\ln n)^7\le q\le p^\lambda$. The remaining marks are served by the every-prime theorem for polynomial orders. The new ingredient at small orders is to use a sum of 32 orbit powers as a multiplier. A single common choice of the binary word in its 32 windows realizes multiplication by this sum. [Every-prime covering theorem at polynomial orders](how-many-disjoint-windows-of-the-original-powers-cover-the-prime-field.md)

## Two cyclotomic estimates on the same primes

Fix $0<\lambda<\min(\xi,1/66)$. Work on the dyad $X=2^{n-1}<p<2^n$. Set $Q_0=n(\ln n)^7$. For large $n$, every $q\ge Q_0$ has $\varphi(q)\ge n$ by the bound $\varphi(q)\gg q/\ln\ln(3q)$. Let $C_n(x)$ be the collision probability of two independent fair binary words at $x$. Outside $o(X/\ln X)$ dyadic primes, simultaneously for all $Q_0\le q\le p^\lambda$ and every element $x$ of order $q$, one has
```math
                      p/Y_x\le p C_n(x)\ll q^5.                         \tag{2}
```
For a nonzero difference word $W$ of degree below $n$ and a primitive complex $`q`$th root $\zeta_q$, the integer $N(W(\zeta_q))$ is nonzero since $\varphi(q)\ge n$. Its absolute logarithmic size is at most $q\ln n$. Each prime with an order-$`q`$ root of $W$ divides this integer, and one prime accounts for at most $q$ such roots. Thus, summing over $Q\le q<2Q$ with $q\ge Q_0$, the total number of prime-root pairs is $O(Q^3\ln n/\ln X)$. Average over $W$, omitting the identical-word event of probability $2^{-n}$. The same bound holds for the sum of $C_n(x)-2^{-n}$ over all prime-root pairs. Since $p 2^{-n}<1$, primes with any $pC_n(x)>2Q^5$ cost $O(X Q^{-2}\ln n/\ln X)$ in this order range. Summing over powers of two $Q\ge Q_0/2$ proves (2).

Write $H_q$ for the subgroup of order $q$ in the prime field when $q\mid p-1$. Fix $k=32$. After a second removal of $o(X/\ln X)$ primes, every $q\le p^\lambda$ and its subgroup satisfy
```math
 \#\{(u_1,\ldots,u_{2k})\in H_q^{2k}:u_1+\cdots+u_k=u_{k+1}+\cdots+u_{2k}\}
                     \ll_k q^k .                                      \tag{3}
```
Indeed for every $q\le(2X)^\lambda$ and every choice of the $2k$ exponents modulo $q$, test the difference at $\zeta_q$. If it is nonzero, its absolute norm is at most $(2k)^q$. Removing every dyadic prime dividing any of these nonzero norms costs $O_k(X^{(2k+2)\lambda}/\ln X)=o(X/\ln X)$. Vanishing in the prime field at order $q$ now implies the same equality amongst the complex $`q`$th roots of unity.

To count the latter equalities, partition the labeled terms of the signed relation into minimal nonempty vanishing blocks. Every block contains at least two terms. Within each block all quotients of the roots have order dividing the product of the primes at most $2k$, by Mann's theorem. Choosing one of $q$ possible anchors for each of at most $k$ blocks leaves only a bounded number of assignments, depending on $k$, including the choices of partition. This proves (3) for every composite or prime $q$ in the range. [Mann, Theorem 1](https://doi.org/10.1112/S0025579300005210)

## A common constant number of windows at small orders

Let $M=\lfloor p^\lambda/(1000k)\rfloor$. Set $t_0=0$ and, independently for $1\le i\le k$, choose $t_i=2i(M+n)+V_i$ with $V_i$ uniform on the integers from zero to $M-1$. These windows are in chronological order. At each $q\le p^\lambda$ the probability assigned to each value of $x^{t_i}$ is at most $1/q+1/M\ll_k1/q$. Define
```math
       Z_x=\sum_{i=1}^k x^{t_i},\qquad B_x=A_x+Z_x A_x.
```
For the sum of $k$ independent uniform subgroup elements, (3) bounds the collision probability by $O_k(q^{-k})$. Its largest individual atom is therefore $O_k(q^{-k/2})$. The joint law of the actual $k$ subgroup draws is bounded pointwise by a constant times the uniform joint law. This proves the same largest-atom bound for $Z_x$.

Write $\nu$ for the uniform probability law on $A_x$ and $\widehat\nu(h)=\sum_a\nu(a)e^{2\pi iha/p}$. At every nonzero $h$, Parseval and the atom bound give
```math
       \mathbb E|\widehat\nu(hZ_x)|^2
          \ll_k q^{-k/2}\sum_z|\widehat\nu(z)|^2
          =q^{-k/2}(p/Y_x)\,O_k(1).
```
The fraction missing from $B_x$ is bounded by $\sum_{h\ne0}|\widehat\nu(h)\widehat\nu(hZ_x)|^2$, as each missing point contributes $1/p$ to the normalized squared distance of the convolved law from uniform. Its expectation is at most $O_k(q^{-k/2}(p/Y_x)^2)\ll_k q^{-6}$ by (2). Summing Markov's bound over at most $q$ marks of each order and over all $q\ge Q_0$ shows that with probability tending to one, every small-order mark simultaneously has $|B_x|>p/2$.

Each element of $B_x$ is realized in the $k+1$ windows at $t_0,\ldots,t_k$, by choosing the same word for the last $k$ endpoint factors. Take an independent integer $R=4(k+1)(M+n)+V$, where $V$ is uniform from zero to $M-1$, and append the translated $k+1$ windows starting at $R+t_i$. For each mark, $B_x+x^R B_x$ fills the field since both summands have more than half the elements. Thus these common $2(k+1)=66$ windows suffice. Their last position is below $p^\lambda/4$ for large primes.

## One list with distinct powers at every order

After these windows append the independent sampler for the polynomial-order theorem with order parameter and horizon parameter both $\lambda$. Use its uncentered random starts $u_j=(j-1)(s m+n)+T'_j$, where $m=\lfloor p^{\lambda/2}\rfloor$, $s$ is a fixed sampler parameter, and each independent $T'_j$ is a sum of $s$ uniform integers in $[0,m)$. Add $\lfloor p^\lambda/2\rfloor$ to each start. Shifting this entire family rescales each of its prefix sumsets. The theorem gives the bound (1) at the large orders with probability tending to one, allowing the 66 prepended windows by enlarging the additive constant. Its uniform lower bound $\ln Y_x\gg n/F(n)$, $F(n)=(\ln n/\ln\ln n)^3$, permits truncation of the high-order sampler after $O_\lambda(F(n))$ windows. The full combined list lies before $p^\lambda$, so its sites are chronologically disjoint and distinct modulo every $q>p^\lambda$. [Probability and times in the polynomial-order theorem](how-many-disjoint-windows-of-the-original-powers-cover-the-prime-field.md#sampling-the-times-in-chronological-order)

For smaller $q$, a pair of windows can intersect modulo $q$ only if their starts differ by a residue of absolute representative below $n$. Each difference can be conditioned to retain a uniform interval summand of length at least $\min(m,M)$. Within either of the first two families a nonzero pair difference retains some $V_i$. Across the two families it retains $V$ from $R$, even at matching indices. For any pair involving the last family, retain a uniform summand from a high-order start that occurs in just one of the two windows. Thus the probability of overlap for each pair at order $q$ is $O(n(1/q+1/m+1/M))$.

There is a further relative-density-one restriction on primes such that
```math
          n F(n)^2 \sum_{q\mid p-1,\ Q_0\le q\le p^\lambda}1/q=o(1).
```
By Brun–Titchmarsh, for $q\le(2X)^\lambda$ the fraction of dyadic primes with $q\mid p-1$ is $O_\lambda(1/\varphi(q))$. The mean of the displayed expression is therefore $O_\lambda(nF(n)^2\ln\ln(3Q_0)/Q_0)=o(1)$. Markov's inequality with the square root of this bound as threshold gives the assertion. The terms $1/m+1/M$ in the overlap bound cost $o(1)$ even after multiplying by $O_\lambda(nF(n)^2)\tau(p-1)$, by the divisor bound $\tau(p-1)=p^{o(1)}$. Consequently the total probability of overlap at any eligible order tends to zero. Intersect this event of distinct powers with the simultaneous covering events. The dyadic exclusions have relative density zero among all primes, completing the proof. [Brun–Titchmarsh inequality, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

The unrestricted size of $s_x$ at the larger orders remains the issue in Lehmer's conjecture. The 66-window bound here concerns the explicitly bounded small-order range.
