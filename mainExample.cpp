#include "comp.h"
#include "loadComp.h"
using namespace std;
using namespace SpeedGene;

int main()
{	   Comp dd;
   	 string oldFile("ped.txt");
   	 string famFile("pedfam.bin");
    	string markerFile("pedmarker.bin");
	
	     int retva = dd.compress(oldFile, famFile, markerFile, false, 1000);
	     if ( retva != 0)
	     {	   cout << "Error to compress the file!" << endl;
	     }
     cout << endl;
              
	     LoadComp *lc = new LoadComp();
	     retva = lc->load(famFile, markerFile, false);
	     if ( retva != 0)
	     {	   cout << "Error to load the file!" << endl;
	     }
	     cout <<endl;
	     
	     // Test 1: genotype_forSubj
	     vector<int> retGeno;
	     int ret = lc->genotype_forSubj("2", "1", 1, retGeno);
	     if(ret == 0)
	     {    cout << "returned genotype for id 1.2 is ";
		      	   for(int i = 0; i < lc->numLoad; i++)
			          {  	int temp = retGeno[i];
			              cout<<temp<<" ";
			          }
		   	      cout << endl;
		          cout << "Correct answer: 310000" << endl;
	    }else
	    {     cout << "The element for id 1.2 does not exist" << endl;
	    }
	    cout << endl;
	   
	    // Test 2: get_allGenotype
	    vector<int> retGeno3;
	    ret = lc->get_allGenotype("A2", retGeno3);
	    if(ret == 0)
	    {     cout << "returned genotype for marker A2 is ";
	          for(int i = 0; i < lc->numPerson; i++)
	          {    int temp = retGeno3[i];
		               cout << temp << " ";
	          }
	          cout << endl;
	          cout << "Correct ans: 2111211111000" << endl;
	     }else
	     {    cout << "The element for A2 does not exist";
	     }
	     cout << endl;
	
     // Test 3: get_allSubjectId	
	     vector<string> retSub;
 	   ret = lc->get_allSubjectId(retSub);
	     for(int i = 0; i < lc->numPerson; i++)
	     {     cout << retSub[i] << " ";
	     }
	     cout << endl;
	     cout << endl;
	     
	     // Test 4: alleleTypes
	     vector<int> retalleles;
	     ret = lc->alleleTypes("A9", retalleles);
	     if( ret == 0 )
	     {     cout << "Marker " << ": A9" << endl;
	 	         cout << "Major Allele: " << retalleles[1] << "   Minor Allele: " << 
		           retalleles[0] << endl;
	     }else
	     {     cout << "Correct: Can't find marker A9"<<endl;
	     }
	     cout << endl;
	     cout << endl;
	     	
	     // Test 5: get_marker	
	     ret = lc->get_marker("A2", "4", "1");
	     if(ret >= 0)
	     {     cout << "returned genotype for marker A2 and id 4 is " << ret << endl;
	           cout << "correct: 1"<<endl;
	     }else
	     {     cout << "*****The element for A2 and id 4 does not exist" << endl;
	     }
	     cout << endl;
	     cout << endl;
	     
	     // Test 6: get_subjects
	     lc->get_subjects("1");
	
	     // Test 7: get_person
	     person p1;
	     ret = lc->get_person("1", "1", p1);
	     if (ret != 0) 
	     {     cout << "***** Cannot find person with id 1 and pid 1!" << endl;
	     }
	     cout << "P1 index: " << p1.index << endl;
 	   cout << "pedigree ID: "  << p1.pid << endl;
	     cout << "subject ID: " << p1.iid << endl;
	     cout << "father ID: "  << p1.fid << endl;
	     cout << "mother ID: "  << p1.mid << endl;
	     cout << "sex: "        << p1.sex << endl;
	     cout << "affection status: " << p1.aff << endl;
	     cout << endl;
	     
	     // Test 8: print
	     ofstream outF("out.txt");
	     ret = lc->print(outF);
	     if(ret!=0)
	     {		cout <<"***** Error to print the genotypes!" <<endl;
	     }
	     outF.close();
	     
	     // Test 9: partial loading
	     ret = lc->load(famFile, markerFile, 3, 1);
	     if ( ret != 0)
	     {	   cout << "Error to load the file!" << endl;
	     }
   
   	 cout << "Number of markers loaded: " << lc->numLoad << endl;
	     return retva;	
	
	     
} 
