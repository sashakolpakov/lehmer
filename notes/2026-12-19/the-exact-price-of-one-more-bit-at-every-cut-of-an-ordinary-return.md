# The exact price of one more bit at every cut of an ordinary return

The following comparison uses only counts of pairs of binary words with equal sum. It holds at every length and gives a criterion for an exponential number of subset sums. The graph, its eigenvectors and the lifting unit are absent from the test.

## The finite inequality

Let $v_1,\ldots,v_l$ belong to an abelian group. Write $S$ for the log number of distinct subset sums, $R$ for the probability that two independent fair subsets have equal sum, and $p_j$ for $1/4,1/2,1/4$ at $j=-1,0,1$. Thus $R$ is the probability that $\sum_i \xi_i v_i=0$ for independent digits with this law.

For each $i$ omit position $i$ and condition the remaining signed reading to be zero. Write $\mu_i$ for the law of the partial sum strictly before $i$ under that conditioning. Put

~~~math
         C_i=\sum_x\sqrt{\mu_i(x)\mu_i(x+v_i)},\qquad
                        E=\sum_{i=1}^l (1-C_i).
~~~

The order of the list can be arbitrary.

**Theorem.** One has

~~~math
   \boxed{\displaystyle
       E/8\le -\ln R\le36E,\qquad E/8\le S\le3456E .}                 \tag{1}
~~~

There is no cost for the number of cuts or for the rank of the group in the constants. The second assertion uses Cauchy–Schwarz and the [largest atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Indeed $R$ lies between the reciprocal support size and the largest atom of one reading, so $-\ln R\le S\le96(-\ln R)$.

## A square of four weights

At a fixed site put $v=v_i$. Let $a(x)$ be the unrestricted probability that the preceding signed sum is $x$ and $b(x)$ the unrestricted probability that the following signed sum is $-x$. Then

~~~math
   Z=\sum_x a(x)b(x),\quad Z'=\sum_x a(x)b(x+v),\quad
         R=(Z+Z')/2,\qquad \mu_i(x)=a(x)b(x)/Z .
~~~

The sum with $-v$ in place of $v$ is also $Z'$ by symmetry. Moreover $Z'\le Z$ because the distribution of the reading with site $i$ omitted is the autocorrelation of the corresponding binary distribution. Thus $1\le Z/R\le2$.

At $x$ form the four nonnegative numbers

~~~math
 \begin{aligned}
  g&=\sqrt{a(x)b(x)}, &g'&=\sqrt{a(x+v)b(x+v)},
  \\ w&=\sqrt{a(x)b(x+v)}, &w'&=\sqrt{a(x+v)b(x)} .
 \end{aligned}
~~~

Since $gg'=ww'$, the sum of the four squared differences along this square satisfies

~~~math
 \begin{aligned}
  D(x)&=(w-g)^2+(w'-g')^2+(w-g')^2+(w'-g)^2
      \\ &=(g-g')^2+(w-w')^2+(g+g'-w-w')^2
      \\ &\le 2\big((g-g')^2+(w-w')^2\big).
 \end{aligned}
~~~

Indeed the last square is at most the absolute difference of the squares of $g+g'$ and $w+w'$, which is $|(g-g')^2-(w-w')^2|$. We have $\sum_x(g-g')^2=2Z(1-C_i)$ and $\sum_x(w-w')^2=2Z'-2Z C_i\le 2Z(1-C_i)$. Hence

~~~math
               2Z(1-C_i)\le\sum_x D(x)\le8Z(1-C_i).                  \tag{2}
~~~

## The two chain rules

Condition all $l$ digits on a zero reading, including the previously omitted digit. Let $h_i^+$ be the conditional relative entropy of digit $i$ to $p$ given the preceding digits, averaged in this conditional law. Define $h_i^-$ using the following digits. The two orders of the entropy chain rule give exactly

~~~math
                   \sum_i h_i^+=\sum_i h_i^-=-\ln R .
~~~

For the first order use $f_j(x)=\sqrt{a(x)b(x+jv)}$ and $F=(\sum_j p_j f_j^2)^{1/2}$. The prefix sum has law $F^2/R$ and at positive mass the conditional digit probabilities are $p_j f_j^2/F^2$. Therefore

~~~math
      \sum_{x,j} p_j(f_j-F)^2
           \le R h_i^+ \le 9\sum_{x,j} p_j(f_j-F)^2 .
~~~

The lower bound is the squared distance of the square roots, from $-\ln t\ge1-t$ applied to square root ratios. For the upper bound use the chi-squared divergence and $0\le f_j/F\le2$.

Pointwise the sum over $j$ is between the variance of $f_j$ under $p$ and twice this variance. Indeed it equals $2F(F-\sum p_j f_j)$. The variance is at least $p_0\sum_{j=\pm1}p_j(f_j-f_0)^2$ by the pair formula and at most $\sum_{j=\pm1}p_j(f_j-f_0)^2$ by testing the center $f_0$. In reverse order use $\sqrt{a(x-jv)b(x)}$ instead. Adding, and shifting the summation variable for the negative orientation of each edge, gives

~~~math
             \tfrac18\sum_x D(x)
            \le R(h_i^++h_i^-)\le\tfrac92\sum_x D(x).
~~~

Use (2), $1\le Z/R\le2$ and sum over $i$ to prove (1).

## An ordinary prime cycle

Take $l=n+1$ and the list $y^n,\ldots,y,1$ in the prime field, with $y\ne0$. Put $P_k(x)$ equal to the probability that two ordinary binary words of length $k$ differ in value by $x$, with $P_0$ concentrated at zero. Having omitted site $i=s+1$, divide all sums by the weight at the omitted site. The prefix becomes $y$ times a signed reading on $s$ powers. The suffix becomes a signed reading on $y^{-1},\ldots,y^{-(n-s)}$. Thus for $0\le s\le n$ set

~~~math
       m_s(x)=
        \frac{P_s(y^{-1}x)P_{n-s}(-y^{n-s}x)}
             {\sum_z P_s(y^{-1}z)P_{n-s}(-y^{n-s}z)}.
~~~

This is a reading with a missing position. The gap is essential. The normalized prefix contains powers $y,\ldots,y^s$ and omits exponent zero. Now $C_{s+1}=\sum_x\sqrt{m_s(x)m_s(x+1)}$. The ordinary support sizes at lengths $n,n+1$ differ by a factor between one and two. Consequently **uniform exponential growth is equivalent to a uniform positive lower bound** on

~~~math
      \frac1{n+1}\sum_{s=0}^n
          \left(1-\sum_x\sqrt{m_s(x)m_s(x+1)}\right)                  \tag{3}
~~~

when $n$ is the bit length of the prime and the order of $y$ is at least $n$. The same criterion works on the dyadic bit lengths by the [small graph equivalence](the-perron-root-on-the-states-of-returning-words.md#a-test-with-no-subset-sums-in-the-statement).
