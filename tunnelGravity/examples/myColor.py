def rgb2int(r,g,b):
    return hex(r*256**2+g*256+b)
def rgba(r,g,b):
    return 
class Mycolor(object):
    r = 0
    g = 0
    b = 0
    a = 1.0
    name ='none'
    def __init__(self,r,g,b,a= 1.0, name='none') -> None:
        self.r=r
        self.g=g
        self.b=b
        self.a=a
        self.name=name
    @property
    def rgbaNorm(self):
        return (self.r/255, self.r/255, self.r/255, self.a)
    @property
    def rgba(self):
        return (self.r, self.r, self.r, self.a)
    @property
    def hex(self):
        # return '#'+str(hex(self.r*256**2+ self.g*256 +self.b)).split('0x')[1]
        #'#'+str(hex(self.r)).split('0x')[1]+str(hex(self.g)).split('0x')[1]+str(hex(self.b)).split('0x')[1]
        return '#'+str(hex(self.r))[-2:].replace('x', '0').upper()+str(hex(self.g))[-2:].replace('x', '0').upper()+str(hex(self.b))[-2:].replace('x', '0').upper()
colorGroup1 = [Mycolor(16,70,128),
               Mycolor(49,124,183),
               Mycolor(109,173,209),
               Mycolor(182,215,232),
               Mycolor(233,241,244),
               Mycolor(251,227,213),
               Mycolor(246,178,147),
               Mycolor(220,109,87),
               Mycolor(183,34,48),
               Mycolor(109,1,31)]
