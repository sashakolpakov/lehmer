# Gaps between power indices coprime to a shifted prime

Fix an integer $u\ge1$. At a prime $2^{n-1}<p<2^n$ call an index $1\le j\le n$ admissible if $\gcd(j,u(p-1))=1$. For an interval $I\subset[1,n]$ let $G_p(I)$ be the longest run of consecutive inadmissible integers in $I$, including runs abutting an endpoint. Put $L=\ln\ln n$. On a set of primes of relative density one, for each fixed $\lambda>0$ and uniformly over all intervals of length at least $\lambda n$,
~~~math
 G_p(I)=(1+o(1))\frac{u(p-1)}{\varphi(u(p-1))}\,L.                 \tag{1}
~~~
The proof in fact supplies the lower bound in every interval of length $n^{2/L}$ for large $n$. In particular selecting primes of any fixed positive dyadic proportion cannot give worst gaps of size $o(L)$ on this scale.

On any prescribed set occupying at least a fixed proportion $\gamma>0$ of the primes in every sufficiently large dyad, a subset occupying at least $\gamma/2$ of **all** primes there has $G_p([1,n])\le C_{u,\gamma}L$. This single subset may also be required to satisfy
~~~math
 \frac1n\sum_{j=1}^n \exp\!\left(c d_j\ln(2+d_j)\right)\le C,\qquad d_j=\operatorname{dist}(j,A_p),
 \qquad A_p=\{j\le n:j\ge1,\ \gcd(j,u(p-1))=1\}.                  \tag{2}
~~~
Here $c,C>0$ depend on $u,\gamma$. The same estimate holds on every $I$ of length at least $\lambda n$ when distance is measured to $A_p\cap I$, with the upper bound also depending on $\lambda$. This controls every fixed polynomial moment on the same primes.

## Prime divisors available in one dyad

Write $X=2^{n-1}$ and sample a prime uniformly in $(X,2X)$. For every fixed $k$ and $A$, uniformly for squarefree $Q\le n^k$, the probability of $Q\mid p-1$ is $1/\varphi(Q)+O_{k,A}(n^{-A})$. This follows by applying Siegel–Walfisz at both dyad endpoints and the prime number theorem at modulus one. In particular for $Q$ a product of at most $k$ distinct primes in $[2,n]$ the probability is $O_k(1/Q)$. [Montgomery and Vaughan, Corollary 11.19](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) · [Kedlaya, Theorem 10.11](https://kskedlaya.org/ant/chap-errorbounds2.html)

Put $y=n^{1/L^2}$. Both the total number of primes $q\le n$ dividing $p-1$ and the number in $2L<q\le y$ are $(1+o(1))L$ with probability tending to one. For either range the expectation is $\sum_q 1/(q-1)+o(1)=(1+o(1))L$ by the reciprocal-prime sum. The difference between the mean and $L$ is $O(\ln L)$ in both cases. Applying the preceding estimate to $q q'$ for distinct primes gives variance $O(L)$, since $\varphi(qq')=\varphi(q)\varphi(q')$ and the uniform errors sum to $o(1)$. Chebyshev allows a relative error tending to zero. For $2\le R<n$ the expected sum of $1/q$ over $R<q\le n$ dividing $p-1$ is $O(1/R)$ by the same single-prime estimate. The contribution from $q>n$ is always $O(1/\ln n)$ since their number is at most $\ln(2X)/\ln n$.

## The largest gap

Take $R=(\ln L)/10$, let $Q$ be the product of the primes $q\le R$ dividing $u(p-1)$, and put $b=\varphi(Q)/Q$. For large dyads all prime factors of $u$ are at most $R$. The prime number theorem gives $Q\le L^{1/2}$, and Mertens' product estimate gives $b\gg1/\ln R$. Except on probability $o(1)$ the reciprocal sum over $q>R$ dividing $u(p-1)$ is $O(1/\sqrt R)=o(b)$ by Markov and the preceding paragraph. Thus $b=(1+o(1))\varphi(u(p-1))/(u(p-1))$ on the retained primes. [Mertens' product formula, Section 3](https://math.dartmouth.edu/~carlp/primitive6final.pdf#page=5)

In each block of $H$ consecutive indices the number coprime to $Q$ is $bH+O(Q)$ by periodicity. Every other prime divisor $q\le n$ of $p-1$ removes at most $H/q+1$ indices. Their total cost is $o(bH)+(1+o(1))L$. Hence for each fixed $\epsilon>0$, every block of length $\lceil(1+\epsilon)L/b\rceil$ in $[1,n]$ contains an admissible index, on primes of dyadic probability $1-o(1)$.

For the lower bound take $H=\lfloor(1-\epsilon)L/b\rfloor$. Seek a block $j+1,\ldots,j+H$ with $j\equiv0\pmod Q$. There are at most $(1-\epsilon)L+O(Q)$ offsets $i$ coprime to $Q$. Assign a different prime divisor $q_i\in(2L,y]$ of $p-1$ to each such offset. There are $(1+o(1))L$ available and all are coprime to $Q$. Impose $j\equiv-i\pmod {q_i}$ along with the condition modulo $Q$. Every index in the block is inadmissible. By the Chinese remainder theorem the starts include a whole residue class of period at most $Qy^L\le L^{1/2}n^{1/L}$. A complete such block fits inside every interval of length $n^{2/L}$ for sufficiently large $n$. This argument for each fixed $\epsilon$, followed by diagonalization and dyadic summation, proves (1).

The factor $u(p-1)/\varphi(u(p-1))$ is bounded in probability. Its logarithm is at most a fixed contribution from $u$ plus $2\sum_{q\mid p-1}1/q$, whose expectation is bounded as above. Choosing the bound large enough after $\gamma$ gives the stated $O(L)$ upper bound outside relative probability less than $\gamma/8$ for large dyads.

## Bounded moments for a typical starting index

For this part fix $R_0$ sufficiently large that every prime factor of $u$ is at most $R_0$. Write $b_0=\prod_{q\le R_0}(1-1/q)\gg1/\ln R_0$. By the reciprocal tail estimate and Markov we can discard probability less than $\gamma/8$ and have $\sum_{R_0<q\le n,\ q\mid p-1}1/q<b_0/8$. Restrict also to the preceding good event $G_p([1,n])\le C_{u,\gamma} L$. For any sufficiently large $H$ (depending on $R_0$), a full block of length $H$ contains at least $3b_0 H/4$ integers with no prime factor at most $R_0$, by fixed periodicity. Primes $R_0<q\le H$ dividing $p-1$ remove at most $H b_0/8+\pi(H)\le b_0 H/4$ indices for all sufficiently large $H$. Therefore an inadmissible block requires at least $b_0H/2$ **distinct** primes $q>H$ dividing $p-1$ to hit it. Each such prime hits at most one index.

Choose a uniform integer start in $[1,n-H+1]$ independently of the prime, with $H\le C_{u,\gamma}L+1$. Take $k=\lfloor b_0H/4\rfloor$. For distinct $q_1,\ldots,q_k\in(H,n]$, put $Q'=\prod_i q_i$. The probability that each hits the block is at most $H^k(1/Q'+O(1/n))$ by counting residue classes. Here $Q'\le n^{O_{u,\gamma}(L)}<X^{1/2}$. Brun–Titchmarsh gives prime probability $O(1/\varphi(Q'))=O(1/Q')$ with an absolute constant even at these varying $k$, since $\prod_i (1-1/q_i)^{-1}\le\exp(2k/H)$. [Brun–Titchmarsh inequality, Section 2](https://www.jeanmariedekoninck.mat.ulaval.ca/fileadmin/Documents/Publications/2018_on_the_values_of_the_euler_function_around_shifted_primes.pdf#page=5)

Summing over ordered distinct tuples bounds the $k$th factorial moment of the number of hits. On the required event the falling factorial is at least $(b_0 H/4)^k$. Thus for $H$ sufficiently large, the probability that the prime is retained and the block inadmissible is at most
~~~math
 C_1(4/b_0)^k\left(\left(\sum_{q>H}q^{-2}\right)^k+
             \frac1n\left(\sum_{q\le n}q^{-1}\right)^k\right)
 \le C_2\exp(-c_1H\ln H)+n^{-1}\exp(O_{u,\gamma}(L\ln L)).
~~~
The constants are independent of $H,n$. For the finitely many smaller $H$ the probability is at most one. The factorial moment is taken before imposing prime retention since the retained event implies the indicated number of hits.

If a uniform index has distance at least $H$ from $A_p$, its forward block of $H$ indices is inadmissible unless the block overflows $n$, at probability cost $O(H/n)$. On retained primes the distance is at most $C_{u,\gamma}L+1$. Sum these tail estimates times $\exp(cH\ln(2+H))$ with $0<c<c_1/2$. The main sum converges. The rounding and boundary terms contribute $n^{-1}\exp(O_{u,\gamma}(L\ln L))=o(1)$. Thus the expectation of the left side of (2), times the indicator of retention, is bounded. Markov with a sufficiently large constant discards less than $\gamma/8$ more primes. Intersecting with the initially prescribed set proves (2) with the stated proportion. For $I$ of length at least $\lambda n$, restrict (2) to its interior and divide by $\lambda$. Only the $O(L)$ indices next to its ends can have a closer admissible index outside $I$ than inside. Their distances to $A_p\cap I$ are $O(L)$, so their extra contribution to the average is $O_{\lambda}(n^{-1}\exp(O_{u,\gamma}(L\ln L)))=o(1)$.
