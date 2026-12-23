"""The experiment of the README: x_new = x + (or -) beta * x_before, decided by a fair coin, starting with 1, 1. A simulation, not a proof."""
import random
random.seed(1)
def last(beta, flips):
    before, x = 1.0, 1.0
    for _ in range(flips): before, x = x, x+(beta if random.random() < .5 else -beta)*before
    return abs(x)
print("beta       flips  below 1   5% of the runs end below   half end below   95% end below   middle growth factor per flip")
for flips in (100, 1000):
    for beta in (.5, .7025832, 1):
        v = sorted(last(beta, flips) for _ in range(2000))
        print(f"{beta:<9}  {flips:<5}  {sum(z < 1 for z in v)/20:4.0f} %   {v[100]:.0e}                     {v[1000]:.0e}            {v[1900]:.0e}           {v[1000]**(1/flips):.3f}")
