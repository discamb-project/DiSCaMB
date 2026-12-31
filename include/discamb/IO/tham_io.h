#pragma once

#include <map>
#include <string>
#include <vector>

namespace discamb{

    namespace tham_io {

        void readAtomTypeElectronDensity(
            const std::string& fName,
            std::vector<double>& electronDensity,
            int& angularGridSize,
            int& radialGridSize,
            int& atomicNumber);
        // returns name of the file containing electron density for atom type with id typeId
        // if the id contains some characters that are not allowed in file names - *,<,>
        // they are replaced by '(st)', '(ls)', '(gt)' in the file name. The reverse operation is performed by fileName2AtomTypeId
        // the file name is constructed as follows: "type_" + typeId
        std::string typeId2FileName(const std::string& typeId);
        // 
        std::string fileName2AtomTypeId(const std::string& fName);

        /**
        Radial function chi(r) = r^l * sum_i radialCoefficients[i] * exp(-exponents[i] * r^2),
        integral of chi^2 r^2 dr is equal to 1, atomic units.
        */
        struct GaussianRadialFunction {
            std::vector<double> exponents;
            // as in the basis set file, they multiply normalized primitives, already included in radialCoefficients
            std::vector<double> contractionCoefficients;
            // include normalization of the primitives and of the contracted function
            std::vector<double> radialCoefficients;
        };

        /**
        Electron density of an atom type in the local coordinate system of the type:
        rho(r, theta, phi) = sum_l sum_m sum_k coefficients[l][l+m][k] chi_lk(r) Y_lm(theta, phi)
        Y_lm are real spherical harmonics normalized to 1 ('wave function normalized'),
        chi_lk are the basis functions for the chemical element with given atomic number.
        */
        struct AtomTypeGaussianDensity {
            std::string typeId;
            int atomicNumber = 0;
            // [l][l+m][k]
            std::vector<std::vector<std::vector<double> > > coefficients;
        };

        /** Electron densities of atom types expanded in real spherical harmonics and functions Gaussian * r^l. */
        struct GaussianDensityBank {
            std::string basisSetName;
            // basis[atomic number][l][k]
            std::map<int, std::vector<std::vector<GaussianRadialFunction> > > basis;
            std::vector<AtomTypeGaussianDensity> types;
        };

        // the file format is described in the header of the files generated with writeGaussianDensityBank

        void writeGaussianDensityBank(const std::string& fName, const GaussianDensityBank& bank);
        void readGaussianDensityBank(const std::string& fName, GaussianDensityBank& bank);
    }

}

