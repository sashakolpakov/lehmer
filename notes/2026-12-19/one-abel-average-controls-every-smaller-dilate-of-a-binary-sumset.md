# One Abel average controls every smaller dilate of a binary sumset

There is a Tauberian converse for the four-digit counts. A single truncated Abel average at one rational argument controls the entire profile up to the truncation. The estimate holds for any centrally symmetric set in any finite abelian group. It uses the triangle inequality for sumsets.

## One finite inequality

Let $B$ be a finite set with $|B|>1$ in an abelian group and suppose $-B$ is a translate of $B$. Let $U$ be an automorphism. Use natural logs and set

~~~math
       S=\ln |B|,\qquad f(k)=\ln|B+U^k B|-S,\qquad k\in\mathbb Z .
~~~

For $N\ge8$ put $z=1-1/N$ and form the single number

~~~math
       A_N=\frac1N\sum_{k=1}^{N-1} z^{k-1}
                           \left(f(k)-\frac{k}{N}f(N)\right).
~~~

**Theorem.** Uniformly in all the data,

~~~math
 \boxed{\displaystyle
       0\le A_N,\qquad
       \max_{1\le k\le N}\left|f(k)-\frac{k}{N}f(N)\right|
                                      \ll\sqrt{S A_N}.}                \tag{1}
~~~

For every fixed $0<\epsilon<1/2$ the maximum on $\epsilon N\le k\le(1-\epsilon)N$ is $O_\epsilon(A_N)$. In particular $A_N=o(S)$ is necessary and sufficient for a linear profile to error $o(S)$ up to $N$. This is an assertion about the truncated sum. It does not need estimates for powers beyond $N$.

### The triangle inequality and a decreasing sequence

We have $f(-k)=f(k)$ and $0\le f(k)\le S$. Moreover

~~~math
                         f(a+b)\le f(a)+f(b).
~~~

Indeed for nonempty finite sets $X,Y,Z$ one has $|X-Z||Y|\le |X-Y||Y-Z|$. Fix one representation $x-z$ of each difference and use the injection $(x-z,y)\mapsto(x-y,y-z)$. Apply it to $B,U^aB,U^{a+b}B$. Central symmetry permits sums in place of differences. In particular $f(k)\le f(i)+f(i+k)$ for every $i$.

Put $g(k)=f(k)-k f(N)/N$ for positive $k$ and $H_j=\sum_{k=1}^j g(k)$. Summing $g(k)\le g(i)+g(k-i)$ over $1\le i<k$ gives

~~~math
       (k-1)g(k)\le2H_{k-1},\qquad
           \frac{H_k}{k(k+1)}\le\frac{H_{k-1}}{(k-1)k} .              \tag{2}
~~~

Since $g(N)=0$, the first inequality at $N$ gives $H_{N-1}\ge0$. Hence $H_j\ge0$ throughout. In particular the **sharp** average through every earlier index $h$ satisfies

~~~math
                 \frac1h\sum_{k=1}^h f(k)
                         \ge \frac{h+1}{2N}f(N)\qquad (h\le N).
~~~

Partial summation makes the Abel excess nonnegative as well,

~~~math
      NA_N=z^{N-2}H_{N-1}
                    +(1-z)\sum_{j=1}^{N-2}z^{j-1}H_j .
~~~

Thus $\sum_{j=1}^{N-1}H_j\ll N^2 A_N$, since $z^N$ is bounded below by an absolute positive constant. By (2) the sum through any $j<N$ is at least

~~~math
               \frac{H_j}{j(j+1)}\sum_{i=1}^j i(i+1)
                                      =\frac{j+2}{3}H_j .
~~~

Consequently

~~~math
       H_j\ll N^2 A_N/(j+2),\qquad
               g(k)\le C N^2 A_N/(k^2-1) \qquad(2\le k\le N).         \tag{3}
~~~

Also $g(k)\ge-g(N-k)$ for $1\le k<N$ by subadditivity. These estimates prove the interior bound when $\epsilon N\ge2$. For $\epsilon N<2$ the missing bound on $g(1)=H_1$ follows directly from (3), since $N<2/\epsilon$.

### Controlling the two ends

Every $k\le N/2$ satisfies $g(k)\ge-C'A_N$ by (3) at $N-k$. Thus

~~~math
                   \sum_{k\le N/2} g(k)_+\ll NA_N
~~~

by (3) at $j=\lfloor N/2\rfloor$. If $A_N\le S/N^2$ this already bounds each positive term by $O(\sqrt{SA_N})$. If $A_N\ge S/64$ the conclusion is immediate from $|g(k)|\le S$.

In the remaining range put $h=\lfloor N\sqrt{A_N/S}\rfloor$. For $k\le N/4$ use the triangle inequality with a difference of powers,

~~~math
                  g(k)\le g(i)+g(k+i)+2i f(N)/N .
~~~

Average this over $1\le i\le h$. Both sums of positive parts use only indices through $N/2$, so

~~~math
                    g(k)\ll NA_N/h+hS/N\ll\sqrt{SA_N}.
~~~

For larger $k$ the upper bound follows from (3). The lower bound follows by reflection at $N$ since $g(k)\ge-g(N-k)$ and $g(N)=0$. This proves (1).

## A single weighted inequality at the first crossing

Take $B$ to be the ordinary binary sumset of the first $n=2^j$ powers of $y$ at an $n$-bit prime $p$, with $y$ of order at least $n$. It has the required symmetry by bit complementation. Use $U(x)=2x$ in the additive group. Each $f(k)$ then uses just the four digits $0,1,2^k,2^k+1$ at each position. Define

~~~math
   m=\min\{1\le k\le n:f(k)\ge S/2\},\qquad
   Q=2S-\ln|B+y^nB|,\qquad \rho=S/n,\qquad T=\ln(1/\rho).
~~~

Set $m=n$ when the list is empty. If uniform exponential growth fails, the [first crossing estimate (11)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#the-abel-mean-and-a-sharp-cutoff-using-only-four-digits) gives near-minima with $m\to\infty$, $\rho\to0$ and

~~~math
          0\le A_m\ll Q\rho^{1/3}/T,\qquad
                    0\le A_{2m}\ll Q\rho^{1/3}/T .                    \tag{4}
~~~

Indeed $f(k)=Sk/(2m)+O(Q\rho^{1/3}/T)$ through $2m$, including both endpoints in (4). Conversely at any first crossing with $m\ge8$ the condition $A_{2m}=o(S)$ by itself forces

~~~math
        f(2m)=S-o(S),\qquad
          \max_{1\le k\le 2m}|f(k)-Sk/(2m)|=o(S).
~~~

For this converse assume the crossing occurs, so $f(m)\ge S/2$. Use the interior conclusion at $k=m$ and the bound $f(2m)\le S$ to obtain $0\le S-f(2m)\ll A_{2m}$. Now use (1). The converse recovers the leading shape. Its error near the ends can exceed the small error in (4).

In particular a sufficient positive result would be the following one-sided inequality. In the [finite near-minimum range](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#what-would-prove-uniform-growth), for every sufficiently large $j$ and sufficiently small $\rho$ with a crossing $8\le m\le n$, prove

~~~math
                  A_{2m}\ \ge\ Q\rho^{1/3}/\sqrt T .
~~~

The first-crossing theorem guarantees an actual crossing on the selected sequence, and (4) then rules out this lower bound. The nonnegativity proved here leaves the required positive margin open.
