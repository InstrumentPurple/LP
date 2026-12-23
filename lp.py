#!/usr/bin/python
# Version 0.27alpha
# June 23, 2026
# must run: python -m pip install sympy
# No AI used here


#MIT License

#Copyright (c) 2026 InstrumentPurple(Github)

#Permission is hereby granted, free of charge, to any person obtaining a copy
#of this software and associated documentation files (the "Software"), to deal
#in the Software without restriction, including without limitation the rights
#to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
#copies of the Software, and to permit persons to whom the Software is
#furnished to do so, subject to the following conditions:
#
#The above copyright notice and this permission notice shall be included in all
#copies or substantial portions of the Software.
#
#THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
#IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
#FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
#AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
#LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
#OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
#SOFTWARE.

DEFAULT_ERROR_MARGIN=0.00000000001

from math import sqrt
import sympy
from sympy import S
import re
import copy
from fractions import Fraction


def withinError(subj: float, perfect:float, delta:float) -> float:
    dist = abs(subj - perfect)
    if dist <= delta:
        return perfect
    return subj

class Vec:
    def __init__(self, dim: int,undefined:bool=False ):
        self.dimen = dim
        self.vals: list[float] = []
        self.undef = undefined
        for i in range(0,dim):
            self.vals.append(0.0)

    def print(self):
        if self.undef:
            print("undefined")
        for val in self.vals:
            print(val)

    def dotp(self, rhs: "Vec") -> float:
        total = 0.0
        for (val1,val2) in zip(self.vals, rhs.vals):
            total += val1*val2
        return total

    def length(self) -> float:
        total = 0.0
        for val in self.vals:
            total += val**2.0

        return sqrt(total)

    def magnitude(self) -> float:
        return self.length()

    def norm(self) -> "Vec":
        if len(self.vals) < 1:
            u=Vec(0)
            u.undef=True
            return u

        l = self.length()

        if withinError(l,0.0, DEFAULT_ERROR_MARGIN) == 0.0:
            z=Vec(self.dimen) # zero vector
            return z

        nw = Vec(self.dimen)
        for i in range(0,self.dimen):
            nw.vals[i] = self.vals[i] / l

        return nw

    def isPerpen(self, rhs: "Vec") -> bool:
        return withinError(self.dotp(rhs),0.0,DEFAULT_ERROR_MARGIN) == 0.0

    def isUnitVec(self):
        return withinError(self.length(),1.0, DEFAULT_ERROR_MARGIN) == 1.0

    def subt(self, rhs: "Vec") -> "Vec":
        result = Vec(len(rhs.vals))
        for i in range(0,len(result.vals)):
            result.vals[i] = self.vals[i] - rhs.vals[i]

        return result

    def cross(self, rhs: "Vec"):
        result = Vec(3)
        if len(self.vals) < 3 or len(rhs.vals) < 3:
            result.undef=True
            return result

        result.vals[0] = self.vals[1] * rhs.vals[2] - self.vals[2]*rhs.vals[1]

        result.vals[1] = self.vals[2] * rhs.vals[0] - self.vals[0]*rhs.vals[2]

        result.vals[2] = self.vals[0] * rhs.vals[1] - self.vals[1] * rhs.vals[0]

        return result

    def toRowMatrix(self) -> "Matrix":
        m=Matrix(1,len(self.vals),0)
        m.values[0]=self.vals[0:]
        m.resetDimensions()
        return m

    def toColMatrix(self) -> "Matrix":
        m=Matrix(len(self.vals),1,0)
        for c in range(0,len(self.vals)):
            m.values[c][0] = self.vals[c]
        return m

    def sympyValueOfX(self) -> dict["str",float]:
        x = "x"
        i = 0

        tmpstr=""
        cur = {}
        while i < len(self.vals):
            tmpstr = x + str(i)
            cur[tmpstr] = self.vals[i]
            i += 1

        return cur

    def add(self, rhs: "Vec") -> "Vec":
        tmp=Vec(rhs.dimen)
        if self.dimen == rhs.dimen:
            for i in range(0,self.dimen):
                tmp.vals[i] = self.vals[i] + rhs.vals[i]
        else:
            tmp.undef = True
        return tmp

    def scale(self, scalar: float) -> "Vec":
        scaled=copy.deepcopy(self)
        for i in range(0, self.dimen):
            scaled.vals[i] *= scalar
        return scaled

    def eq(self, rhs: "Vec") -> bool:
        evalu = True
        if self.dimen != rhs.dimen:
            return False

        for (l,r) in zip(self.vals,rhs.vals):
            if withinError(l,r,DEFAULT_ERROR_MARGIN) != r:
                evalu = False
                break

        return evalu

    def resetDimension(self):
        self.dimen = len(self.vals)

    def getComponent(self, ontoV: "Vec") -> float:
        return self.dotp(ontoV)/ontoV.dotp(ontoV)

    def projOnto(self, ontoV: "Vec") -> "Vec":
        return ontoV.scale(self.getComponent(ontoV))

    def cosBetween(self, other: "Vec") -> float:

        lself = self.length()
        lother = other.length()

        if withinError(lself,0.0,DEFAULT_ERROR_MARGIN) == 0.0 or withinError(lother,0.0,DEFAULT_ERROR_MARGIN) == 0.0:
            return 0.0

        return self.dotp(other)/( lself * lother)




class LocatedVec:
    def __init__(self, dim: int):
        self.A = Vec(dim)
        self.B = Vec(dim)
    def set(self, A: list[float], B: list[float]):
        self.A.vals=A
        self.B.vals=B
    def fromOrigin(self) -> Vec:
        return self.B.subt(self.A)
    def isParallel(self, rhs: "LocatedVec") -> bool:
        okay = convertRowVecsToMatrix(self.fromOrigin(), rhs.fromOrigin()).niceRowReduce()

        return okay.rank() == 1
    def isPerpen(self, rhs: "LocatedVec") -> bool:
        return self.fromOrigin().isPerpen(rhs.fromOrigin())
    def eq(self, rhs: "LocatedVec") -> bool:
        return self.B.subt(self.A).eq(rhs.B.subt(rhs.A))


class paramLine:
    def __init__(self, startPoint: Vec, OtherPoint: Vec):
        self.A = OtherPoint.subt(startPoint)
        self.startPoint = startPoint

    def eval(self, atT: float) -> Vec:
        return self.A.scale(atT).add(self.startPoint)


class Matrix:
    def __init__(self, r: int, c: int, defaultInit: bool=True, isUndefined: bool=False):
        self.values: list[list[float]] = []
        row: list[float] = []
        self.rows=r
        self.cols=c
        self.undef=isUndefined

        if r <0 or c < 0:
            self.undef = True
            return

        for i in range(0,c):
            row.append(0.0)

        for i in range(0,r):
            self.values.append(row[0:len(row)]) # deep copy

        if defaultInit:
            if c == r: # is a square
                for i in range(0,c):
                    self.values[i][i] = 1.0

    def plop(self, rowNum: int, colNum: int, toAbsorb: "Matrix"):
        for i in range(0, toAbsorb.rows):
            for j in range(0, toAbsorb.cols):
                if rowNum + i >= len(self.values) or colNum+j >= self.cols or i >= toAbsorb.rows or j >= toAbsorb.cols:
                    continue
                self.values[rowNum + i][colNum + j] = toAbsorb.values[i][j]

    def transpose(self) -> "Matrix":
        done = Matrix(self.cols,self.rows)
        for r in range(0,self.rows):
            tmp=self.toRowVecAt(r)
            done.setPlaceVecCol(r,tmp)
        return done

    def print(self):
        if self.undef:
            print("undefined")

        maximumLenOfNum = 0
        for r in range(0,self.rows):
            for c in range(0,self.cols):
                if len(str(self.smartChop(r,c))) > maximumLenOfNum:
                    maximumLenOfNum = len(str(self.smartChop(r,c)))

        for r in range(0,self.rows):
            for c in range(0,self.cols):
                leng = len(str(self.smartChop(r,c)))
                delta = maximumLenOfNum - leng
                print(" " * delta, end="")
                print(str(self.smartChop(r,c)) + " ", end="")
            print()

    def ratTuple(self, r:int, c:int) -> tuple[str, str]:
        toPrep = self.smartChop(r,c)
        rat = Fraction(toPrep).limit_denominator()
        return (str(rat.numerator), str(rat.denominator))


    def printAsRat(self):
        if self.undef:
            print("undefined")
        divSymbLen = len("/")
        maximumLenOfNum = 0
        for r in range(0,self.rows):
            for c in range(0,self.cols):
                nVal, dVal = self.ratTuple(r,c)
                if len(nVal) > maximumLenOfNum or (len(nVal + dVal) + divSymbLen) > maximumLenOfNum:    
                    if int(dVal)==1 and len(nVal) > maximumLenOfNum and not((len(nVal + dVal) + divSymbLen) > maximumLenOfNum):
                        maximumLenOfNum = len(nVal)
                    else:
                        maximumLenOfNum = (len(nVal + dVal) + divSymbLen)

        for r in range(0,self.rows):
            for c in range(0,self.cols):
                nVal, dVal = self.ratTuple(r,c)
                leng=0
                if int(dVal)==1:
                    leng = len(nVal)
                else:
                    leng = len(nVal + dVal) + divSymbLen
                delta = maximumLenOfNum - leng
                
                print(" " * delta, end="")
                if int(dVal)==1:
                    print(str(nVal) + " ", end="")
                else:
                    print(str(nVal) + "/" + str(dVal) + " ", end="")
            print()

    def mul(self, rhs: "Matrix") -> "Matrix":
        dest=Matrix(self.rows, rhs.cols,0)

        curTotal=0.0
        if self.cols == rhs.rows:
            #for each entry in the dest
            for r in range(0, dest.rows):
                for c in range(0, dest.cols):
                    #calc dot product
                    curTotal = 0.0
                    for lhsc in range(0, self.cols):
                        curTotal += self.values[r][lhsc] * rhs.values[lhsc][c]
                    dest.values[r][c] = curTotal
        else:
            dest=Matrix(0,0,0,True)

        return dest

    def setPlaceVecCol(self,ident: int, col: Vec):
        for r in range(0, self.rows):
            self.values[r][ident] = col.vals[r]
        return

    def setPlaceVecRow(self,ident: int, col: Vec):
        for r in range(0, self.cols):
            self.values[ident][r] = col.vals[r]
        return

    def placeVecCol(self,ident: int, col: Vec) -> "Matrix":
        newmat = copy.deepcopy(self)
        for r in range(0, newmat.rows):
            #print("r",r)
            newmat.values[r][ident] = col.vals[r]
        return newmat

    def placeVecRow(self, ident: int, row: Vec) -> "Matrix":
        newmat = copy.deepcopy(self)
        for c in range(0,newmat.cols):
            newmat.values[ident][c] = row.vals[c]
        return newmat

    def toColVec(self) -> Vec:
        cur = Vec(self.rows)
        for i in range(0,self.rows):
            cur.vals[i] = self.values[i][0]
        return cur

    def toRowVec(self) -> Vec:
        v=Vec(len(self.values[0]))
        v.vals = self.values[0][0:]
        return v

    def toColVecAt(self, at: int) -> Vec:
        cur = Vec(self.rows)
        for i in range(0,self.rows):
            cur.vals[i] = self.values[i][at]
        return cur

    def toRowVecAt(self, at: int) -> Vec:
        v=Vec(len(self.values[at]))
        v.vals = self.values[at][0:]
        return v

    def load(self, path: str):
        fh = open(path, "r")
        rawData = fh.read()
        fh.close()
        rawData = re.sub(r' +', ' ', rawData)
        lines = rawData.split('\n')

        cleanLines = []
        for line in lines:
            line = re.sub("\r?", "", line)
            cleanLines.append(line)

        almost = []
        for cleanLine in cleanLines:
            if cleanLine == "":
                continue
            almost.append(cleanLine.split(' '))

        finished = []
        for row in almost:
            workingRow = []

            for elm in row:
                if elm == "":
                    continue
                workingRow.append(float(elm))
            finished.append(workingRow)

        self.values = finished
        self.rows = len(finished)
        self.cols = len(finished[0])

    def save(self, path: str):
        with open(path, "w") as f:
            for i in range(0,self.rows):
                for j in range(0, self.cols):
                    if j + 1 == len(self.values[i]):
                        f.write(str(self.values[i][j]))
                    else:
                        f.write(str(self.values[i][j]) + " ")
                f.write("\n")

    def scaleRow(self, rowNum:int, by:float):
        if not(rowNum < len(self.values)):
            self.undef = True
            return

        i = 0
        while i < len(self.values[rowNum]):
            self.values[rowNum][i] *= by
            i += 1

    def scaleSubtractRows(self,scalar:float, srcRow:int, destRow:int):
        for spot in range(0,self.cols):
           self.values[destRow][spot] -= (scalar*self.values[srcRow][spot])

    def scaleAddRows(self,scalar:float, srcRow:int, destRow:int):
        for spot in range(0,self.cols):
           self.values[destRow][spot] += (scalar*self.values[srcRow][spot])

    def rowReduce(self) -> "Matrix":
        workingMat = copy.deepcopy(self)

        skipZeroCol = {}
        # ensure non zeros in pivot entries
        found = False
        for pivot in range(0,min([workingMat.rows, workingMat.cols])):
            if withinError(workingMat.values[pivot][pivot],0.0,DEFAULT_ERROR_MARGIN) == 0.0:
                #try to find non-zero in rows below the pivot
                for i in range(pivot + 1, workingMat.rows):
                    if withinError(workingMat.values[i][pivot],0.0,DEFAULT_ERROR_MARGIN) != 0.0:
                        workingMat.scaleAddRows(1.0, i, pivot)
                        found = True
                        break
                if not found:
                    #try to find non-zero above pivots
                    j = pivot -1
                    while j >= 0:
                        if withinError(workingMat.values[j][pivot],0.0,DEFAULT_ERROR_MARGIN) != 0.0:
                            workingMat.scaleAddRows(1.0, j, pivot)
                            found = True
                            break
                        j -= 1
                    if not found: # entire column is zero
                        skipZeroCol[pivot]=True
                found=False

        for pivot in range(0,min([workingMat.rows, workingMat.cols])):
            if pivot in skipZeroCol:
                continue
            pivotVal = workingMat.values[pivot][pivot]
            if withinError(pivotVal,0.0,DEFAULT_ERROR_MARGIN) == 0.0:
                continue
            workingMat.scaleRow(pivot, 1.0/pivotVal)
            for spot in range(pivot+1,min([workingMat.rows, workingMat.cols])):
                workingMat.scaleSubtractRows(workingMat.values[spot][pivot],pivot, spot)

        for pivot in range(1,min([workingMat.rows, workingMat.cols])):
            if pivot in skipZeroCol:
                continue
            i = pivot -1
            while i >= 0:
                workingMat.scaleSubtractRows(workingMat.values[i][pivot],pivot,i)
                i -= 1

        return workingMat

    def niceRowReduce(self) -> "Matrix":
        dest = copy.deepcopy(self)
        dest = dest.rowReduce()
        return dest.closeInts().swiftKarate()

    def findx(self) -> Vec:
        got = self.niceRowReduce()
        #if got.rows+1 != got.cols:
        #    ve=Vec(got.rows) # if you don't check undef you might have an invalid array access if set to 0
        #    ve.undef=True
        #    return ve
        #got.print()
        return got.toColVecAt(got.cols-1)

    def countLeadingOnes(self):
        count = 0
        for i in range(0,self.rows):
            for j in range(0,self.cols):
                if withinError(self.values[i][j],1.0,DEFAULT_ERROR_MARGIN) == 1.0:
                    count += 1
                    break
        return count

    def rank(self) -> int:
        workingMat = self.niceRowReduce()
        return workingMat.countLeadingOnes()

    def scale(self, scalar: float) -> "Matrix":
        dest = copy.deepcopy(self)
        for i in range(0, dest.rows):
            dest.scaleRow(i, scalar)
        return dest

    def eq(self, rhs: "Matrix") -> bool:
        if self.cols !=  rhs.cols or self.rows != rhs.rows:
            return False
        for rowl,rowr in zip(self.values, rhs.values):
            if len(rowl) != len(rowr):
                return False
            for (l,r) in zip(rowl,rowr):
                if withinError(l,r,DEFAULT_ERROR_MARGIN) != r:
                    return False
        return True

    def isSymmetric(self):
        t = self.transpose()
        return self.eq(t)

    def add(self, rhs: "Matrix") -> "Matrix":
        dest = Matrix(rhs.rows, rhs.cols)
        if rhs.cols != self.cols or rhs.rows != self.rows:
            dest.undef = True
            return dest

        i,j=0,0
        while i < self.cols:
            while j < self.rows:
                dest.values[j][i] = self.values[j][i] + rhs.values[j][i]
                j += 1
            i += 1
            j=0

        return dest

    def inverse(self) -> "Matrix":
        dest = Matrix(self.rows, self.cols*2)

        i,j=0,0

        while i < self.rows:
            while j < self.cols:
                dest.values[i][j] = self.values[i][j]
                j += 1
            j=0
            i += 1


        i=0
        j=self.cols

        while i < self.rows and j < (self.cols*2):
            dest.values[i][j]=1.0

            i += 1
            j += 1

        done = dest.niceRowReduce()
        dest2 = Matrix(self.rows, self.cols)

        i = self.cols
        j = 0
        while j < done.rows:
            while i < done.cols:
                dest2.values[j][i-self.cols] = done.values[j][i]
                i += 1
            i = 0
            j += 1

        return dest2

    def closeInts(self) -> "Matrix":
        dest=Matrix(self.rows,self.cols)

        for i in range(0,self.rows):
            for j in range(0,self.cols):
                intg = int(self.values[i][j])
                dec = self.values[i][j] - float(intg)

                if (1.0 - dec) < DEFAULT_ERROR_MARGIN:
                    dest.values[i][j] = float(intg + 1)
                else:
                    delta = abs(self.values[i][j] - float(intg))
                    if delta < DEFAULT_ERROR_MARGIN:
                        dest.values[i][j] = float(intg)
                    else:
                        dest.values[i][j] = self.values[i][j]

        return dest

    def smartChop(self, r: int, c: int) -> str:
        workingNum = str(self.values[r][c])
        return re.sub(r'0{10,200}\d+?$','0',workingNum)

    def swiftKarate(self) -> "Matrix":
        dest = Matrix(self.rows, self.cols)
        for r in range(0, self.rows):
            for c in range(0, self.cols):
                chopped = self.smartChop(r,c)
                dest.values[r][c] = float(chopped)
        return dest

    def trace(self) -> float:
        total = 0.0
        for pivot in range(0,min(self.rows, self.cols)):
            total += self.values[pivot][pivot]
        return total

    def detPrep(self, col: int) -> "Matrix":
        prepared = Matrix(self.rows-1,self.cols-1)

        for i in range(0, self.rows-1):
            for j in range(0, self.cols-1):
                if j >= col:
                    prepared.values[i][j] = self.values[i+1][j+1]
                else:
                    prepared.values[i][j] = self.values[i+1][j]

        return prepared

    def detSign(self, i: int):
        if i % 2 == 0:
            return 1.0
        else:
            return -1.0

    def det(self) -> float:
        if self.rows != self.cols:
            return 0.0
        if self.rows == 2 and self.cols == 2:
            return self.values[0][0] * self.values[1][1] - self.values[0][1] * self.values[1][0]

        result = 0.0
        cur = Matrix(0,0)
        for i in range(0,self.cols):
            cur = self.detPrep(i)
            result += self.detSign(i) * self.values[0][i] * cur.det()

        return result

    def resetDimensions(self):
        self.rows = len(self.values)
        self.cols = len(self.values[0])

    def rowEq(self, rhs: "Matrix") -> bool:
        me = self.niceRowReduce()
        rhs = rhs.niceRowReduce()
        return me.eq(rhs)

    def singleEq(self, r: int, c: int, eqThis: float) -> bool:
        return withinError(self.values[r][c], eqThis, DEFAULT_ERROR_MARGIN) == eqThis

    def isConsistent(self) -> bool:
        counter=0
        toCheck = self.niceRowReduce()

        for r in range(0,toCheck.rows):
            counter=0
            for c in range(0,toCheck.cols):
                if not toCheck.singleEq(r,c,0.0):
                    counter += 1

            if counter == 1:
                return False

        return True

    def det2(self) -> float:
        pivR=0
        pivC=0
        if self.cols==2 and self.rows==2:
            return self.det()
        
        if self.singleEq(pivR,pivC,0.0):
            return self.det()
        
        #Chio's method

        piv = self.values[pivR][pivC]
        factor = 1.0/(piv**(float(self.rows)-2.0))
        workMat = Matrix(2,2)
        workDets = Matrix(self.rows-1,self.cols-1)
        for r in range(0,workDets.rows):
            for c in range(0,workDets.cols):
                workMat.values = [[piv,self.values[0][c+1]],[self.values[r+1][0], self.values[r+1][c+1]]]
                workDets.values[r][c] = workMat.det()
        
        return factor * workDets.det2()

    #assumes it's augmented
    def countFree(self) -> int:
            excludeB = 1
            rnk = self.rank()
            return self.cols - rnk - excludeB


    #assumes it's augmented
    def giveFreeVars(self, freeVars: list[float]) -> Vec:
        if self.countFree() != len(freeVars):
            err_ = Vec(1)
            err_.undef = True
            return err_

        rnk = self.rank()
        reduced = self.niceRowReduce()
        #do the nullspace
        total = reduced.toColVecAt(reduced.cols-1)
        for (col,v) in zip(range(rnk,rnk+len(freeVars)),freeVars):
                calced = reduced.toColVecAt(col).scale(v)
                total = total.add(calced)

        me = Matrix(self.rows,rnk+1)

        #copy non-free coeffs
        for col in range(0,rnk):
            me.setPlaceVecCol(col,reduced.toColVecAt(col))

        me.setPlaceVecCol(rnk,total.scale(-1.0))
        solus = me.findx()
        for item in freeVars:
            solus.vals.append(item)
        solus.resetDimension()

        return solus


def pointBetween(a: Vec, b: Vec, lamb: float) -> Vec:
    dest=Vec(a.dimen)
    if lamb >= 0.0 and lamb <= 1.0:
        aprime = a.scale(lamb)
        bprime = b.scale(1.0 - lamb)
        dest = aprime.add(bprime)
        return dest
    dest.undef = True
    return dest


class LTransformation:
    def __init__(self, exprList): # i'm not even going to try the typehint. A list of sympy expressions
                                  # that use xN's Symbols where N is in 0..L where L is the len(self.fn)
        self.fn=exprList
    def evaluate(self,v: Vec) -> Vec:
        dest = Vec(len(self.fn))
        if v.dimen == len(self.fn):
            for i,expr in zip(range(0,len(self.fn)),self.fn):
                dest.vals[i] = expr.subs(v.sympyValueOfX())
        return dest

    def findMatrix(self):
        lenoffn =len(self.fn)
        aubreyPlaza = Matrix(lenoffn,lenoffn)

        zero = Vec(lenoffn)
        for i in range(0,lenoffn):
            unit = copy.deepcopy(zero)
            unit.vals[i] = 1
            aubreyPlaza.setPlaceVecCol(i,self.evaluate(unit))

        return aubreyPlaza

class Tableau:
    def __init__(self,topleft: Matrix,rightHandSide: Matrix,Obj: Matrix):
        self.topLeft = topleft
        self.rightHandSide=rightHandSide
        self.obj = Obj

#I don't know how usefull it is but it's something
class LinearProgram:
    def __init__(self, objective: sympy.Mul, restrictions: list[sympy.LessThan]):
        self.obj = objective
        self.rest = restrictions
        self.addedSlack = False
        self.slacks = []

    def feasible(self, xVals: dict[str,float]) -> bool:
        #enforce non-negativity
        stillNonNeg = True
        for (s,f) in xVals.items():
            stillNonNeg = stillNonNeg and (f >= 0.0)

        if not stillNonNeg:
            return False

        #check user inputed ineqs
        stillGood = True
        for rst in self.rest:
            stillGood = stillGood and rst.subs(xVals)
            if not stillGood:
                break

        return stillGood

    def maxSolution(self, allVert: list[dict[str,float]]) -> tuple[float, dict[str,float]]:
        solved: list[tuple[float, dict[str,float]]] = []

        for vert in allVert:
            solved.append( (self.obj.subs(vert),vert) )

        maximum=solved[0]
        for s in solved:
            if s[0] >= maximum[0]:
                maximum=s

        return maximum

    def addSlackVars(self): # really should be called rewrite to cannonical form
        pre = "s"
        count = 0

        equalities: list[sympy.Eq] = []
        slacks = []
        for ineq in self.rest:
            equalities.append(sympy.Eq(ineq.lhs + sympy.Symbol(pre + str(count)), ineq.rhs))
            slacks.append(sympy.Symbol(pre + str(count)))
            count += 1
        self.slacks = slacks
        self.rest = equalities
        self.addedSlack = True

    

    def generateObj(self) -> Matrix:
        mat=Matrix(1,len(self.obj.as_coefficients_dict()))
        objd = self.obj.as_coefficients_dict()
        cur = 0
        for n in objd:
            mat.values[0][cur] = objd[n]
            cur += 1
        for i in range(cur,len(self.slacks) + cur - 1):
            mat.values[0].append(0)
        mat.resetDimensions()

        return mat

    def generateTableau(self) -> Tableau:
        return Tableau(self.generateTopLeftOfTableau(), self.generateRightOfTableau(), self.generateObj())

    def simplexMin(self) -> Vec:
        pass



# sets all free variables to zero when len(points) > rows
def AffineComb(*points: Vec) -> Vec:
    destMat = Matrix(len(points[0].vals),len(points)-1)

    track=0
    if len(points)+1 == len(points[0].vals):
            for point in points:
                destMat.setPlaceVecCol(track, point)
            solus = destMat.findx()
            if sumsToOne(solus.vals):
                return solus
            else:
                tmp=Vec(len(points[0].vals))
                tmp.undef=True
                return tmp


    # place translated vectors V_2 through V_N into a matrix
    track=1
    while track < len(points):
        destMat.setPlaceVecCol(track-1,points[track].subt(points[0]))
        track += 1

    solus = destMat.findx()
    # fill in the last coeffient for V_1
    c_1=0.0
    for c_k in solus.vals:
        c_1 -= c_k
    c_1 += 1

    #pour the solutions and c_1 into the same vector
    destVec = Vec(len(solus.vals)+1)
    destVec.vals[0] = c_1

    track=1
    while track < len(destVec.vals):
        destVec.vals[track]= solus.vals[track-1]
        track += 1

    return destVec


def AffineCombUseFree(points: list[Vec], freeVars: list[float]) -> Vec:
    destMat = Matrix(len(points[0].vals),len(points)-1)

    track=0
    if len(points)+1 == len(points[0].vals):
            for point in points:
                destMat.setPlaceVecCol(track, point)
            solus = destMat.findx()
            if sumsToOne(solus.vals):
                return solus
            else:
                tmp=Vec(len(points[0].vals))
                tmp.undef=True
                return tmp


    # place translated vectors V_2 through V_N into a matrix
    track=1
    thinking = []
    while track < len(points):
        thinking.append(points[track].subt(points[0]))
        track += 1
    destMat2 = convertColVecsToMatrix(*thinking)

    solus = destMat2.giveFreeVars(freeVars)
    print("0000000000000000000000000000000")
    # fill in the last coeffient for V_1
    c_1=0.0
    for c_k in solus.vals:
        c_1 -= c_k
    c_1 += 1

    #pour the solutions and c_1 into the same vector
    destVec = Vec(len(solus.vals)+1)
    destVec.vals[0] = c_1

    track=1
    while track < len(destVec.vals):
        destVec.vals[track]= solus.vals[track-1]
        track += 1

    return destVec



def sumsToOne(coeffs: list[float]) -> bool:
    total = 0.0
    for ce in coeffs:
        total += ce

    return withinError(total,1.0,DEFAULT_ERROR_MARGIN) == 1.0

# for Matrix(n,n+1)
def checkAffine(aug: Matrix) -> bool:
    coeffs = aug.findx()
    return sumsToOne(coeffs.vals)

def convertColVecsToMatrix(*vecs) -> Matrix:
    dest=Matrix(len(vecs[0].vals),len(vecs))
    for i in range(0,dest.cols):
        dest.setPlaceVecCol(i, vecs[i])
    return dest

def convertRowVecsToMatrix(*vecs) -> Matrix:
    dest=Matrix(len(vecs),len(vecs[0].vals))
    for i in range(0,dest.rows):
        dest.setPlaceVecRow(i, vecs[i])
    return dest

def convertMatrixToColVecs(source: Matrix) -> list[Vec]:
    dest = []

    for i in range(0, source.cols):
        dest.append(source.toColVecAt(i))

    return dest




if __name__=="__main__":
    print("Begining tests / examples... ")

    I = Matrix(2,2)
    I.values=[[1,1],[0,2]]
    P = Matrix(2,1)
    P.values=[[3],[8]]
    print("I*P")
    I.mul(P).print()
    print()
    print()
  


    g=Matrix(2,2)
    g.values = [[1.5,1.3],[1.6, 0.4]]
    print()
    print("g")
    g.print()
    print()
    g.transpose().print()

    print()
    print("rank of g: ", end="")
    print(g.rank())

    print()
    print("m*g")
    m=Vec(2)
    m.vals=[5.0,0.0]

    m_ = m.toColMatrix()
    Ax=g.mul(m_) # m_ is rhs because it is x in Ax
    Ax.print()

    print()
    print("n")
    n=Vec(2)
    n.vals=[1.3,1.0]
    n.print()
    n.scale(2.0).print()
    n.add(m).print()


    #A=Matrix(0,0)
    #load automatically adjusts the dimensions to that of the matrix in the text file
    #A.load('./testmat2.txt')
    #A.print()
    #print()

    #ve=A.findx()
    #ve.print()

    #ve2=A.rowReduce()
    #ve2.print()

    #Q=Matrix(0,0)
    #Q.load("./testrank.txt")
    #print("rank of Q: ", end="")
    #print(Q.rank())

    #H=Matrix(0,0)
    #H.load("./testmat3.txt")
    #H.rowReduce().print()


    x0 = sympy.Symbol('x0')
    x1 = sympy.Symbol('x1')

    #objective function set up
    y = x0*8.5 - x1/3.0

    # restrictions
    k = (5.9*x0 + 2.2*x1 <= 260)
    k2 = (7.8*x0 + 3.1*x1 <= 100)

    u=Vec(2)
    u.vals=[1,2]
    v=Vec(2)
    v.vals=[-2,2]
    w=Vec(2)
    w.vals=[0,4]
    p=Vec(2)
    p.vals=[3,7]
    q=Vec(2)
    q.vals=[5,3]
    aff=AffineComb(u,v,w,p,q)
    print(aff.vals)

    V = [Vec(3),Vec(3),Vec(3),Vec(3)]
    V[0].vals = [-3.0,1.0,1.0]
    V[1].vals = [0.0,4.0,-2.0]
    V[2].vals = [4.0,-2.0,6.0]
    V[3].vals = [17.0,1.0,5.0]

    aff=AffineComb(*V)
    print(aff.vals)
    print()


    print("check affine")
    g=Matrix(3,4)
    g.values=[[1,1,4,1],[2,6,4,1],[1,1,1,1]]
    print(checkAffine(g))

    term = Matrix(2,2)
    term2 = Matrix(2,2)
    term2.values = [[1,1],[1,1]]
    s = term.add(term2)
    s.print()

    print()

    A=Matrix(2,2)
    A.values=[[1,2],[7,9]]
    invr = A.inverse()
    print("should see identity")
    A.mul(invr).closeInts().print()

    print()
    print("shave methods test")
    U=Matrix(2,2)
    U.values=[[1.2,-41.999999999999999999],[-500.0000000000034,5]]
    U.closeInts().print()
    print()
    print(U.swiftKarate().values)

    print()
    print()
    print("should see identity again since U is invertible")
    U.niceRowReduce().print()

    print()

    L=pointBetween(V[0],V[1],0.5)
    print("exactly halfway between V[0] and V[1]")
    L.print()

    print()
    print("the list of Vecs V as column vectors")
    cv = convertColVecsToMatrix(*V)
    cv.print()

    print()

    print("the list of Vecs V as row vectors")
    rv = convertRowVecsToMatrix(*V)
    rv.print()

    # defaultInit controls how the matrix is initialized if you want all 0s
    # You must have False as your third argument. it's diagonal will be 1s otherwise
    z = Matrix(2,2,False)
    z.print()

    o = Matrix(2,2,True)
    o.print()

    # it only produces identity when it is square
    ni = Matrix(2,3)
    ni.print() # non-square
    ni.values=[[1,2,3],[6,7,8]]

    got = convertMatrixToColVecs(convertColVecsToMatrix(*V))
    got[0].print()
    got[1].print()

    #ni.save("./lp_test.txt")
    #B = Matrix(0,0)
    #B.load("./lp_test.txt")
    #B.scale(20).print()

    symmet = Matrix(20,20,True)
    print("trace of identity of size 20")
    print(symmet.trace())

    print("composition tests: All should be true")
    print(symmet.isSymmetric())

    print(V[2].cross(V[1]).isPerpen(V[2]))
    print(V[1].cross(V[2]).isPerpen(V[1]))
    print(V[0].cross(V[3]).isPerpen(V[0]))

    print(V[0].norm().isUnitVec())
    print(V[1].norm().isUnitVec())
    print(V[2].norm().isUnitVec())

    result=V[0].add(V[1]).subt(V[1])
    print(result.eq(V[0]))

    result=(V[1].add(V[2]).subt(V[2])).scale(2.0)
    print(result.eq(V[1].scale(2.0)))

    print()
    print("determinates")
    L = Matrix(3,3)
    L.values=[[1,5,0],[2,4,-1],[0, -2, 0]]
    L.print()
    print("cofactor expansion")
    print(L.det())
    print("Chio expansion")
    print(L.det2())

    L2 = Matrix(4,4)
    L2.values=[[5,-7,2,2],[0,3,0,-4],[-5,-8,0,3],[0,5,0,-6]]
    L2.print()
    L2.print()
    print("cofactor expansion")
    print(L2.det())
    print("Chio expansion")
    print(L2.det2())
    L3 = Matrix(2,2)
    L3.print()
    print("cofactor expansion")
    print(L3.det())
    print("chio expansion")
    print(L3.det2())

    # Lay 4th ed, 1.9 problem 17
    print()
    # must be using symbols of xN
    x0 = sympy.Symbol("x0")
    x1 = sympy.Symbol("x1")
    x3 = sympy.Symbol("x3")

    T = LTransformation([x0 + 2.0*x1,
                         0 * x1, # a trick to get to always be zero while allowing calls to .subs
                         2.0*x1 + x3,
                         x1 - x3])

    beau = T.findMatrix()
    beau.closeInts().print()

    print()

    gv = Vec(3)
    hv = Vec(2)
    if not(gv.add(hv).undef):
        print("undef should have been on and isn't")
    else:
        print("success")

    E = Matrix(3,3)
    E.values=[[1,0,0],[0,0,1],[0,0,0]]
    print(E.rank())
    print()

    print("should see True")

    G = Matrix(2,3)
    G.values=[[2,2,2],[4,5,1]]
    H = Matrix(2,3)
    H.values=[[1,1,1],[4,5,1]]
    print(G.rowEq(H))

    print("should see False")
    N = Matrix(2,3)
    N.values=[[1,2,1],[4,5,1]]
    print(G.rowEq(N))

    print()
    print("should see False")
    print(E.isConsistent())
    print("should see True")
    print(N.isConsistent())

    M = Matrix(1,1)
    N.print()
    N.plop(1,1,M)
    N.print()

    lvA = LocatedVec(3)
    lvA.set([80.0,90.0,1.0],[2.0,3.0,4.0])
    lvB = LocatedVec(3)
    lvB.set([80.0,90.0,3.0],[2.0,3.0,6.0])
    print("")
    lvA.fromOrigin().print()
    print("Should see True")
    print(lvA.isParallel(lvB))
    print("Should see False")
    print(lvA.isPerpen(lvB))
    print("should see True")
    print(lvA.eq(lvB))

    # Problems from "Calculus of Several Variables" by Serge Lang
    # Page 31 problem 3 subscript (c)
    A3 = Vec(3)
    B3 = Vec(3)
    A3.vals=[2.0,-1.0,5.0]
    B3.vals=[-1.0,1.0,1.0]
    print()
    A3.projOnto(B3).print()
    A3.projOnto(B3).toColMatrix().printAsRat()
    #problem 5

    print()
    # subscript (a)
    A=Vec(2)
    B=Vec(2)
    A.vals = [1.0,-2.0]
    B.vals = [5.0,3.0]
    print(A.cosBetween(B))


    # Na,H,C,O
    sodmBiCarb = Vec(4)
    sodmBiCarb.vals = [1.0,1.0,1.0,3.0]

    citric = Vec(4)
    citric.vals = [0.0,8.0,6.0,7.0]

    sodmCitrate = Vec(4)
    sodmCitrate.vals=[3.0,5.0,6.0,7.0]

    water = Vec(4)
    water.vals=[0.0,2.0,0.0,1.0]

    carbonDi = Vec(4)
    carbonDi.vals = [0.0,0.0,1.0,2.0]

    zero = Vec(4)

    print()
    togetherAndMoveSide2 = convertColVecsToMatrix(sodmBiCarb,citric,sodmCitrate.scale(-1.0),water.scale(-1.0),carbonDi.scale(-1.0),zero)

    print(togetherAndMoveSide2.countFree())
    togetherAndMoveSide2.printAsRat()
    
    print()
    P = Vec(3)
    P.vals=[1.0,-3.0,4.0]
    Q = Vec(3)
    Q.vals=[5.0,1.0,-2.0]
    para = paramLine(P,Q)
    para.eval(1.0/3.0).print()

    print("para at 1/3 results as reduced fractions")
    para.eval(1.0/3.0).toColMatrix().printAsRat()
    print()

    testZeroCol = Matrix(2,3)
    testZeroCol.values = [[0,1,2],[0,2,9]]
    testZeroCol.niceRowReduce().print()
