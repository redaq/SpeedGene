#ifndef _LOADCOMP_H_
#define _LOADCOMP_H_

#include <string>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <cctype>
#include <cstdlib>

using namespace std;

namespace SpeedGene {
	

	
struct person{
	int  index;
	string pid;
	string iid;
	string fid;
	string mid;
	char sex;
	char aff;
	
};

struct BITS2
{ unsigned char bits1: 1;
	unsigned char bits2: 1;
	unsigned char bits3: 1;
	unsigned char bits4: 1;
	unsigned char bits5: 1;
	unsigned char bits6: 1;
	unsigned char bits7: 1;
	unsigned char bits8: 1;
};



class LoadComp 
{
private:
	char **alleles;
	map<string, int> *markerNames; //marker names and index in the array
	char** markers;   //array of markers
	bool* availM;  //Markers that have already been loaded
	map<string, int> *mapPeople;  //map people id and index in the array of persons
	person** people;  //array of pointers of persons
	int startM;  //the starting marker position of the section loaded

	bool memPriority; 	
	vector<char>** dataC;

        //convert between binary number and decimal number
	unsigned int getLocationR(const bool* const index, const int bitPer);
	int readOneByte(ifstream& in, bool* retArray);
	int checkReadBits(const ifstream& in);
	
	int applyAlg1(const int numChar, const int markerj, ifstream& marker);
	int applyAlg2(const int markerj, ifstream& marker, const int bitPer, const int byteForBitPer, const int resForBitPer);
	int applyAlg3(const int markerj, ifstream& marker, const int bitPer, const int byteForBitPer, const int resForBitPer);
	
	int applyAlg1Mem(const int numChar, const int markerj, vector<int>& retGenotypes);	
	int applyAlg2Mem(const int markerj, const int bitPer, const int byteForBitPer, const int resForBitPer, vector<int>& retGenotypes);
	int applyAlg3Mem(const int markerj, const int bitPer, const int byteForBitPer, const int resForBitPer, vector<int>& retGenotypes);
public:
	int numPerson;
	int numMarker; //number of markers
	int numLoad; //the number markers loaded;

	//constructor
	LoadComp();
	~LoadComp();

	//load only a section of the file
	int load(const string& fam, const string& mfile, const int totalSec, const int sec);

	//load the entire file at once
	int load(const string&fam, const string& mfile, const bool memoryPriority);
	
	//return all the genotypes for one proband
	int genotype_forSubj(const string& iid, const string& pid, const int allele, vector<int>& retGenotypes);
    
	//return all the probands' genotypes for a given marker
	int get_allGenotype(const string& markerName, vector<int>& retGenotypes);
	int get_allSubjectId(vector<string>& retSubjects); //complement with get_AllGenotype to get the probands id in the order of the markers appeared in the returned array
	
    //print out the corresponding marker's major allels and minor allele
	int alleleTypes(const string& markerName, vector<int>& retAlleles); 
	
	//return the alleles at the given marker for the given proband
	int get_marker(const string& markerName, const string& iid, const string& pid); 
	
	//return all the subjects in the pedigree
	void get_subjects(const string& pid);
	
	//Access person information 
    int get_person(const string& iid, const string& pid, person& retPerson);
	
	//Print the genotypes for all the markers for all the subjects
	int print(ofstream& fout);
	
};
}

#endif 
