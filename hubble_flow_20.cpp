#include <iostream>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <string>
#include <random>
#include <vector>

  // define constants
#define MASS 139.57
#define CONST 1.4399645472428273 //HBARC*ALPHA*C = 197.3269804/137.0359991;

using namespace std;
 // build struct for the cloud position:
struct charged_particles
{
    double rx;
    double ry;
    double rz;
    int charge;
};  
  
vector<charged_particles> charges;

// Function for Euler formula
void euler( double t0, double px0,double py0,double pz0, double x0,double y0,double z0, double dt)
{
   ofstream outdata;
   // open the text file  
      
   outdata.open ( "hubble_flow_20.txt",ios::app);
   
   // initialization of parameters:
   double t = t0, px  = px0, py =py0, pz = pz0, r=0;
   double x = x0, y = y0, z= z0;
   double rmax = 3000.; // distance is in fm 
   double p = 0;
   
   // iteration loop:
   while(r<rmax)
   { 
     t += dt;
        	
     p      = sqrt (pow (px,2) + pow (py , 2)+ pow (pz,2));          
     double gamma   =  sqrt( 1 + pow(p,2)/ pow (MASS,2)); 
     // initialization of Force
     double Fx = 0;
     double Fy = 0;
     double Fz = 0;
     // Applaying the iteration for each particle:
     for(auto & it: charges)
     {
       double dx  =  it.rx - x;                    
       double dy  =  it.ry - y;
       double dz  =  it.rz - z;  
       double d   =  sqrt(dx*dx + dy*dy + dz*dz);   
       Fx  +=   CONST * it.charge * dx/pow(abs(d),3); 
       Fy  +=   CONST * it.charge * dy/pow(abs(d),3);
       Fz  +=   CONST * it.charge * dz/pow(abs(d),3);
     }
     px  +=  dt * Fx;
     py  +=  dt * Fy;
     pz  +=  dt * Fz;
     x   +=  dt *px/( MASS* gamma) ;
     y   +=  dt *py/( MASS* gamma) ;
     z   +=  dt *pz/( MASS* gamma) ;
                
     r   = sqrt(pow(x-x0,2) + pow(y - y0,2) + pow(z - z0,2));  
     // Hubble Flow:
     for(auto & it: charges)
     {
        it.rx *=  1+dt/t;
        it.ry *=  1+dt/t;
        it.rz *=  1+dt/t;
     }            //end
      
   }
   cout <<"value of r ="<<r<<endl;                     
   cout << "The value of momentum at  t = "  << t << " fms/c is " <<" p =  "<<p << "MeV "<<endl;
   cout << "px = " << px  << " MeV    "<< "py =   "<<py<< "MeV    " << "pz =   " <<pz<< " MeV "<<endl ;
   cout <<"x=  "<<x<<"fm   "<< "y = "<< y <<"fm   "<<"z = " <<z<<"fm "<<endl; 
   
   // renormalization the time:
   double energy = sqrt(p*p + MASS*MASS);
   double velocity = p/energy;
   double t_expected = r/velocity;
   
   cout << "ACTUAL TIME:\t" << t << "\t EXPECTED TIME:\t" << t_expected << "\t DIFFERENCE:\t" << t-t_expected << endl;
   outdata  << t-t_expected <<endl;
   // close the output file:
   outdata.close();
}                        

// Driver program
int main()
{
  
  for(int icharge=0; icharge < 1000; icharge++)
  {
	  default_random_engine gen;
	  normal_distribution<double>gauss(0.0,1.5);
	  uniform_real_distribution<double> uniform1(-1.0,1.0);  
	  gen.seed(icharge*time(NULL));
	  charged_particles ch;
	  ch.rx = gauss(gen);
	  ch.ry = gauss(gen);
	  ch.rz = gauss(gen);
	  ch.charge = uniform1(gen)>0?1:-1;
	  charges.push_back(ch);
  }
    // Initial Values
  double t0 = 0.;
  double x0 = 5.;
  double y0 = 0.5;
  double z0 = 0.1;
  double px0 = 0.;
  double py0 = 20.;
  double pz0 = 0.;
  double dt = 0.2;
    
  euler(t0,px0,py0,pz0,x0,y0,z0,dt);
    
  return 0;
}


