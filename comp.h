#ifndef _COMP_H_
#define _COMP_H_

#include <fstream>
#include <cstdlib>
#include <string>
#include <vector>
#include <iostream>
#include <cstring>
#include "math.h"


using namespace std;

namespace SpeedGene {
	

struct BITS
{ unsigned char bits1: 1;
  unsigned char bits2: 1;
  unsigned char bits3: 1;
  unsigned char bits4: 1;
  unsigned char bits5: 1;
  unsigned char bits6: 1;
  unsigned char bits7: 1;
  unsigned char bits8: 1;
};

class Comp {

public:
	Comp();
	int compress(const string& oldFile, const string& famFile, const string& markerFile, const bool memoryPriority, const int numSNPsToStore);
	
private:
	int num;			//number of markers
	int numPerson;		//number of subjects in the dataset
	int **alleleCount;	//count the number of alleles for each allele type
	char **alleleInd;	//record the allele indicated by the counter
	
	int* numHomoAt0;	//Array to store the number of homozygous genotype for each marker
	int* numHeter;     	//Array to store the number of heterzygous genotype for each marker
	int* numHomoAt1;	//Array to store the number of homozygous genotype for each marker at index 1 of alleleInd
	int* numMissing;	//Array to store the number of missing genotypes for each marker
	
	int* algAll;		//Array to store the algorithm number used to compress each marker
	vector<int>* lineLength;	//vector to store the line length of each marker/pedigree file
	int bitPer;		//The number of bits  needed to store the index of subjects
	
	int getMajorAlleles(ifstream &old, ofstream &newfam);   //Compute the MAF and find out the major and minor alleles
	bool* getLocation(const unsigned int numb, const int bitsNeed);   //Convert the index to a binary digits
	int writeAlleleTypeToMarkerFile(ofstream &mfile);		     //Write the major and minor allele types to the marker file
	int writeTableToMarkerFile(ofstream &mfile);			     // write the table indicating the location of each compressed marker in the marker file , for fast loading of specific marker
	int writeMarkers(ifstream& old2, ofstream &mfile);			// Write the markers to file
	int writeInAlgI(ifstream &old2, ofstream &mfile, const int i, const int markerColumn, const int secondLine); // Write the markers to file using algorithm I
	int writeInAlgII(ifstream &old2, ofstream &mfile, const int i, const int markerColumn, const int secondLine); // write the markers to file using algorithm II
	int writeInAlgIII(ifstream &old2, ofstream &mfile, const int i, const int markerColumn, const int secondLine);// Write the markers to file using algorithm III
	int writeInAlgISpeed(ifstream &old2, ofstream &mfile, const int i, const char* markerOrig); //Write the markers to the file using algorithm I, with faster implementation
	int writeInAlgIISpeed(ifstream &old2, ofstream &mfile, const int i, char* markerOrig); // Write the markers to the file using algorith II, with faster implementation
	int writeInAlgIIISpeed(ifstream &old2, ofstream &mfile, const int i, char* markerOrig); // Write the markers to the file using algorithm III, with faster implementation
	int writeOneByte(ofstream& mfile, const bool* const rem, const int start);
// Write an 8 bits array to file as one byte
	int checkReadBits(const ifstream& in);				//check whether there is more to bits to read or if there is error reading one bit
	
	
	
};
}

#endif 
