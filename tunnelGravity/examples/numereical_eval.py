import numpy as np

if __name__ == "__main__":
    a = np.array([1.2677e-02, 3.9601e-04, 2.8004e-04])
    b = np.array([-3.7213e-09, -1.1624e-10, -8.2203e-11])
    c = np.array([-8.8891e-10, -2.7768e-11, -1.9636e-11])
    print(b/a)
    print(c/a)

    d = np.array([1., 2., 3.])
    e = np.array([5.1053e-7, 1.0211e-6, 1.5316e-6])
    f = np.array([2.1617e-6, 4.3235e-6, 6.4852e-6])
    print(e/d)
    print(f/d)
    print(-1.899813e-15/-3.721257e-9)
