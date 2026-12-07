import numpy as np
def EC2lnEC(EC, maxEC=10, minEC= 1e-3):
    """
    Convert EC to lnEC
    :param EC: EC value
    :param maxEC: max EC value
    :param minEC: min EC value
    :return: lnEC value
    """
    # if np.any(EC < minEC):
    #     raise ValueError("EC value is smaller than minEC")
    # if np.any(EC > maxEC):
    #     raise ValueError("EC value is larger than maxEC")
    return np.log(EC-minEC)-np.log(maxEC-EC)

def lnEC2EC(lnEC, maxEC=10, minEC= 1e-3):
    """
    Convert lnEC to EC
    :param lnEC: lnEC value
    :param maxEC: max EC value
    :param minEC: min EC value
    :return: EC value
    """
    return (minEC+ maxEC*np.exp(lnEC))/(1+np.exp(lnEC))

def EC_partial_lnEC(lnEC, maxEC=10, minEC= 1e-3):
    """
    Partial derivative of lnEC with respect to EC
    :param EC: EC value
    :param maxEC: max EC value
    :param minEC: min EC value
    :return: partial derivative of lnEC with respect to EC
    """
    return (maxEC-minEC)*np.exp(lnEC)/(1+np.exp(lnEC))/(1+np.exp(lnEC))

if __name__ == "__main__":
    maxEC=0.5
    minEC= 1e-3
    EC = np.array([0, 2e-3, 1e-2, 1e-1, 1, 1e60], dtype=np.float64)
    print(f"EC: {EC}")
    lnEC = EC2lnEC(EC, maxEC, minEC)
    print(f"lnEC: {lnEC}")
    EC = lnEC2EC(lnEC, maxEC, minEC)
    print(f"EC: {EC}")
    dlnEC = EC_partial_lnEC(lnEC, maxEC, minEC)
    print(f"ECdlnEC: {dlnEC}")
    print(f"=======COMPLEX INPUT=================")
    EC = np.array([0, 2e-3, 1e-2, 1e-1, 1, 1e60], dtype=np.complex128)
    print(f"EC: {EC}")
    lnEC = np.real(EC2lnEC(EC, maxEC, minEC))
    print(f"lnEC: {lnEC}")
    EC = np.real(lnEC2EC(lnEC, maxEC, minEC))
    print(f"EC: {EC}")
    dlnEC = np.real(EC_partial_lnEC(lnEC, maxEC, minEC))
    print(f"ECdlnEC: {dlnEC}")


