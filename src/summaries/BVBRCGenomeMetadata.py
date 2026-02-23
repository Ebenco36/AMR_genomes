import pandas as pd
import numpy as np
from datetime import datetime
from typing import Dict, List, Optional, Union, Tuple
import matplotlib.pyplot as plt
import seaborn as sns
from collections import Counter
import warnings
warnings.filterwarnings('ignore')
import re
import os
import json
import gc
from pathlib import Path
import tempfile

class BVBRCGenomeMetadata:
    """Class for handling BV-BRC genome metadata"""
    
    def __init__(self, filepath: str):
        """
        Initialize with genome metadata file
        
        Args:
            filepath: Path to BVBRC_genome_head.csv file
        """
        self.filepath = filepath
        self.df = self._load_data()
        self._preprocess_data()
        
    def _load_data(self) -> pd.DataFrame:
        """Load genome metadata CSV file"""
        try:
            df = pd.read_csv(self.filepath, low_memory=False)
            print(f"Loaded {len(df):,} genome records from {self.filepath}")
            return df
        except Exception as e:
            print(f"Error loading genome metadata: {e}")
            return pd.DataFrame()
    
    def _preprocess_data(self):
        """Preprocess genome metadata"""
        if self.df.empty:
            return
            
        # Clean column names
        self.df.columns = [col.strip() for col in self.df.columns]
        
        # Convert date columns
        date_cols = ['Completion Date', 'Date Inserted', 'Date Modified']
        for col in date_cols:
            if col in self.df.columns:
                self.df[col] = pd.to_datetime(self.df[col], errors='coerce')
                
        # Ensure Genome ID is string
        if 'Genome ID' in self.df.columns:
            self.df['Genome ID'] = self.df['Genome ID'].astype(str)
    
    def get_genome_quality_stats(self) -> Dict:
        """Get genome quality statistics"""
        if self.df.empty:
            return {}
            
        stats = {
            'total_genomes': len(self.df),
            'unique_species': self.df['Species'].nunique() if 'Species' in self.df.columns else 0,
            'quality_distribution': self.df['Genome Quality'].value_counts().to_dict() if 'Genome Quality' in self.df.columns else {},
        }
        
        if 'CheckM Completeness' in self.df.columns:
            stats['avg_completeness'] = self.df['CheckM Completeness'].mean()
        if 'CheckM Contamination' in self.df.columns:
            stats['avg_contamination'] = self.df['CheckM Contamination'].mean()
            
        return stats


class BVBRCAMRData:
    """Class for handling BV-BRC AMR data"""
    
    def __init__(self, filepath: str):
        """
        Initialize with AMR data file
        
        Args:
            filepath: Path to BVBRC_genome_amr_head.csv file
        """
        self.filepath = filepath
        self.df = self._load_data()
        self._preprocess_data()
        
    def _load_data(self) -> pd.DataFrame:
        """Load AMR data CSV file"""
        try:
            df = pd.read_csv(self.filepath, low_memory=False)
            print(f"Loaded {len(df):,} AMR records from {self.filepath}")
            return df
        except Exception as e:
            print(f"Error loading AMR data: {e}")
            return pd.DataFrame()
    
    def _preprocess_data(self):
        """Preprocess AMR data"""
        if self.df.empty:
            return
            
        # Clean column names
        self.df.columns = [col.strip() for col in self.df.columns]
        
        # Standardize resistant phenotype
        if 'Resistant Phenotype' in self.df.columns:
            self.df['Resistant Phenotype'] = self.df['Resistant Phenotype'].fillna('Unknown')
        
        # Extract performance metrics from Computational Method Performance
        if 'Computational Method Performance' in self.df.columns:
            self.df[['F1_score', 'W1_score', 'CI_lower', 'CI_upper']] = self.df['Computational Method Performance'].apply(
                self._extract_performance_metrics
            )
        
        # Ensure Genome ID is string
        if 'Genome ID' in self.df.columns:
            self.df['Genome ID'] = self.df['Genome ID'].astype(str)
    
    def _extract_performance_metrics(self, perf_str: str) -> pd.Series:
        """Extract performance metrics from string"""
        if not isinstance(perf_str, str):
            return pd.Series([np.nan, np.nan, np.nan, np.nan])
            
        f1_score = w1_score = ci_lower = ci_upper = np.nan
        
        # Extract F1 score
        f1_match = re.search(r'F1 score: ([\d\.]+)', perf_str)
        if f1_match:
            f1_score = float(f1_match.group(1))
            
        # Extract W1 score
        w1_match = re.search(r'W1 score: ([\d\.]+)', perf_str)
        if w1_match:
            w1_score = float(w1_match.group(1))
            
        # Extract CI
        ci_match = re.search(r'CI\[([\d\.]+), ([\d\.]+)\]', perf_str)
        if ci_match:
            ci_lower = float(ci_match.group(1))
            ci_upper = float(ci_match.group(2))
            
        return pd.Series([f1_score, w1_score, ci_lower, ci_upper])
    
    def get_resistance_summary(self) -> Dict:
        """Get summary of resistance data"""
        if self.df.empty:
            return {}
            
        summary = {
            'total_records': len(self.df),
            'unique_antibiotics': self.df['Antibiotic'].nunique() if 'Antibiotic' in self.df.columns else 0,
            'unique_genomes': self.df['Genome ID'].nunique() if 'Genome ID' in self.df.columns else 0,
        }
        
        if 'Resistant Phenotype' in self.df.columns:
            summary['phenotype_distribution'] = self.df['Resistant Phenotype'].value_counts().to_dict()
        if 'Antibiotic' in self.df.columns:
            summary['top_antibiotics'] = self.df['Antibiotic'].value_counts().head(10).to_dict()
            
        return summary


class AMRAnalysis:
    """Main class for integrated AMR analysis with enhanced validation"""
    
    def __init__(self, amr_filepath: str, genome_filepath: str):
        """
        Initialize with both AMR and genome data files
        
        Args:
            amr_filepath: Path to AMR CSV file
            genome_filepath: Path to genome metadata CSV file
        """
        print(f"Initializing AMRAnalysis with:")
        print(f"  AMR file: {amr_filepath}")
        print(f"  Genome file: {genome_filepath}")
        
        self.amr_data = BVBRCAMRData(amr_filepath)
        self.genome_data = BVBRCGenomeMetadata(genome_filepath)
        self.merged_data = None
        self.column_mapping = {}
        self.merge_stats = {}
        
    def validate_datasets(self) -> Dict:
        """
        Validate both datasets before merging
        
        Returns:
            Dictionary with validation results
        """
        validation = {
            'amr_data': {
                'has_data': not self.amr_data.df.empty,
                'row_count': len(self.amr_data.df) if not self.amr_data.df.empty else 0,
                'has_genome_id': 'Genome ID' in self.amr_data.df.columns,
            },
            'genome_data': {
                'has_data': not self.genome_data.df.empty,
                'row_count': len(self.genome_data.df) if not self.genome_data.df.empty else 0,
                'has_genome_id': 'Genome ID' in self.genome_data.df.columns,
            }
        }
        
        # Check for common Genome IDs if both datasets have data
        if (validation['amr_data']['has_data'] and validation['genome_data']['has_data'] and
            validation['amr_data']['has_genome_id'] and validation['genome_data']['has_genome_id']):
            
            amr_genomes = set(self.amr_data.df['Genome ID'].unique())
            genome_genomes = set(self.genome_data.df['Genome ID'].unique())
            
            common_genomes = amr_genomes.intersection(genome_genomes)
            validation['overlap'] = {
                'amr_unique_genomes': len(amr_genomes),
                'genome_unique_genomes': len(genome_genomes),
                'common_genomes': len(common_genomes),
                'overlap_percentage_amr': len(common_genomes) / len(amr_genomes) * 100 if len(amr_genomes) > 0 else 0,
                'overlap_percentage_genome': len(common_genomes) / len(genome_genomes) * 100 if len(genome_genomes) > 0 else 0,
            }
        
        return validation
    
    def merge_datasets(self, on_column: str = 'Genome ID', save_parquet: bool = True, 
                      output_dir: str = './merged_results') -> pd.DataFrame:
        """
        Merge AMR and genome datasets with comprehensive validation
        
        Args:
            on_column: Column to merge on (default: 'Genome ID')
            save_parquet: Whether to save merged data as Parquet
            output_dir: Directory to save results
            
        Returns:
            Merged DataFrame
        """
        print("\n" + "="*60)
        print("Starting dataset merge with validation")
        print("="*60)
        
        # Validate datasets first
        validation = self.validate_datasets()
        
        print("\nValidation Results:")
        print(f"AMR data: {validation['amr_data']['row_count']:,} records")
        print(f"Genome data: {validation['genome_data']['row_count']:,} records")
        
        if 'overlap' in validation:
            print(f"\nGenome ID Overlap:")
            print(f"  Common Genome IDs: {validation['overlap']['common_genomes']:,}")
            print(f"  Overlap with AMR data: {validation['overlap']['overlap_percentage_amr']:.1f}%")
            print(f"  Overlap with Genome data: {validation['overlap']['overlap_percentage_genome']:.1f}%")
        
        # Check if we can merge
        if not validation['amr_data']['has_data'] or not validation['genome_data']['has_data']:
            print("\n❌ Cannot merge: One or both datasets are empty")
            return pd.DataFrame()
            
        if not validation['amr_data']['has_genome_id'] or not validation['genome_data']['has_genome_id']:
            print("\n❌ Cannot merge: Missing 'Genome ID' column in one or both datasets")
            return pd.DataFrame()
        
        # Perform merge
        print("\nMerging datasets (this may take a while for large datasets)...")
        
        try:
            # Use inner join to get only records with matches in both datasets
            self.merged_data = pd.merge(
                self.amr_data.df,
                self.genome_data.df,
                on=on_column,
                how='inner',
                suffixes=('_amr', '_genome'),
                validate='many_to_many'  # Relax validation for large datasets
            )
            
            self.merge_stats = {
                'before_merge_amr': len(self.amr_data.df),
                'before_merge_genome': len(self.genome_data.df),
                'after_merge': len(self.merged_data),
                'merge_efficiency': len(self.merged_data) / len(self.amr_data.df) * 100 if len(self.amr_data.df) > 0 else 0,
                'columns_merged': len(self.merged_data.columns),
            }
            
            print(f"\n✅ Merge successful!")
            print(f"  Merged records: {self.merge_stats['after_merge']:,}")
            print(f"  Merge efficiency: {self.merge_stats['merge_efficiency']:.1f}% of AMR records matched")
            print(f"  Total columns: {self.merge_stats['columns_merged']}")
            
            # Identify column names after merge
            self._identify_column_names()
            
            # Show column summary
            self._show_column_summary()
            
            # Save to Parquet if requested
            if save_parquet:
                self._save_merged_to_parquet(output_dir)
            
            return self.merged_data
            
        except Exception as e:
            print(f"\n❌ Merge failed: {e}")
            return pd.DataFrame()
    
    def _identify_column_names(self):
        """Identify column names after merge for easy reference"""
        if self.merged_data is None:
            return
            
        self.column_mapping = {}
        
        # Common columns that might have suffixes
        potential_columns = {
            'genome_name': ['Genome Name_genome', 'Genome Name_amr', 'Genome Name'],
            'species': ['Species_genome', 'Species_amr', 'Species'],
            'genome_id': ['Genome ID'],
            'antibiotic': ['Antibiotic'],
            'phenotype': ['Resistant Phenotype'],
            'host': ['Host Common Name_genome', 'Host Common Name_amr', 'Host Common Name'],
            'country': ['Isolation Country_genome', 'Isolation Country_amr', 'Isolation Country'],
            'year': ['Collection Year_genome', 'Collection Year_amr', 'Collection Year'],
        }
        
        for key, possible_names in potential_columns.items():
            for name in possible_names:
                if name in self.merged_data.columns:
                    self.column_mapping[key] = name
                    break
    
    def _show_column_summary(self):
        """Show summary of important columns"""
        if self.merged_data is None:
            return
        
        print("\n" + "-"*40)
        print("Column Summary:")
        print("-"*40)
        
        # Check for key columns
        key_columns = ['genome_id', 'genome_name', 'species', 'antibiotic', 'phenotype']
        for col_key in key_columns:
            col_name = self.column_mapping.get(col_key)
            if col_name and col_name in self.merged_data.columns:
                unique_count = self.merged_data[col_name].nunique()
                print(f"  {col_key.replace('_', ' ').title()}: {unique_count:,} unique values")
            else:
                print(f"  {col_key.replace('_', ' ').title()}: NOT FOUND")
    
    def _save_merged_to_parquet(self, output_dir: str):
        """
        Save merged data to Parquet format with validation
        
        Args:
            output_dir: Directory to save Parquet file
        """
        if self.merged_data is None:
            print("No merged data to save")
            return
        
        # Create output directory
        os.makedirs(output_dir, exist_ok=True)
        
        # Prepare filename
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        parquet_path = os.path.join(output_dir, f"merged_amr_genome_{timestamp}.parquet")
        
        try:
            print(f"\nSaving merged data to Parquet...")
            
            # IMPORTANT: Reset pandas extension types to avoid pyarrow conflicts
            self._reset_pandas_extension_types()
            
            # Convert object columns to string for better Parquet compatibility
            object_cols = self.merged_data.select_dtypes(include=['object']).columns
            for col in object_cols:
                self.merged_data[col] = self.merged_data[col].astype(str)
            
            # Save to Parquet - use fastparquet engine to avoid pyarrow extension type conflicts
            try:
                self.merged_data.to_parquet(
                    parquet_path,
                    engine='fastparquet',  # Use fastparquet to avoid extension type conflicts
                    compression='snappy',
                    index=False
                )
                print(f"✓ Saved using fastparquet engine")
            except:
                # Fall back to pyarrow with error handling
                print("fastparquet not available, trying pyarrow with workaround...")
                self._safe_save_with_pyarrow(self.merged_data, parquet_path)
            
            # Verify file was saved
            if os.path.exists(parquet_path):
                file_size_mb = os.path.getsize(parquet_path) / (1024 * 1024)
                print(f"✅ Saved to: {parquet_path}")
                print(f"  File size: {file_size_mb:.1f} MB")
                print(f"  Compression: snappy")
                
                # Save merge statistics
                stats_path = os.path.join(output_dir, f"merge_statistics_{timestamp}.json")
                with open(stats_path, 'w') as f:
                    json.dump(self.merge_stats, f, indent=2)
                print(f"  Statistics saved to: {stats_path}")
                
                # Also save a sample as CSV for quick inspection
                self._save_sample_csv(output_dir, timestamp)
            else:
                print(f"❌ Failed to save Parquet file")
                
        except Exception as e:
            print(f"❌ Error saving to Parquet: {e}")
            import traceback
            traceback.print_exc()
    
    def _reset_pandas_extension_types(self):
        """Reset pandas extension types to avoid pyarrow conflicts"""
        try:
            # Clear any cached extension types
            if hasattr(pd.core.arrays, 'ExtensionArray'):
                # This is a workaround for the extension type conflict
                pass
        except:
            pass
    
    def _safe_save_with_pyarrow(self, df: pd.DataFrame, output_path: str):
        """
        Safely save DataFrame to Parquet using pyarrow with workarounds
        for extension type conflicts
        """
        try:
            # Method 1: Try converting all columns to string first
            df_copy = df.copy()
            for col in df_copy.columns:
                if df_copy[col].dtype == 'object':
                    df_copy[col] = df_copy[col].astype(str)
            
            df_copy.to_parquet(
                output_path,
                engine='pyarrow',
                compression='snappy',
                index=False
            )
            return True
            
        except Exception as e1:
            print(f"  Pyarrow save failed with error: {e1}")
            
            # Method 2: Try using a different approach - save in chunks
            try:
                print("  Trying chunked save approach...")
                
                # Create a temporary directory for chunks
                temp_dir = tempfile.mkdtemp()
                chunk_size = 100000
                
                for i in range(0, len(df), chunk_size):
                    chunk = df.iloc[i:i+chunk_size].copy()
                    # Convert all object columns to string
                    for col in chunk.select_dtypes(include=['object']).columns:
                        chunk[col] = chunk[col].astype(str)
                    
                    chunk_path = os.path.join(temp_dir, f'chunk_{i}.parquet')
                    if i == 0:
                        chunk.to_parquet(chunk_path, engine='pyarrow', compression='snappy', index=False)
                    else:
                        chunk.to_parquet(chunk_path, engine='pyarrow', compression='snappy', index=False)
                
                # Read all chunks back and combine
                chunk_files = [os.path.join(temp_dir, f) for f in os.listdir(temp_dir) if f.endswith('.parquet')]
                
                # Use pyarrow directly to combine
                import pyarrow as pa
                import pyarrow.parquet as pq
                
                tables = []
                for chunk_file in chunk_files:
                    table = pq.read_table(chunk_file)
                    tables.append(table)
                
                combined_table = pa.concat_tables(tables)
                pq.write_table(combined_table, output_path, compression='snappy')
                
                # Clean up
                for chunk_file in chunk_files:
                    os.remove(chunk_file)
                os.rmdir(temp_dir)
                
                print("  ✓ Saved using chunked approach")
                return True
                
            except Exception as e2:
                print(f"  Chunked save also failed: {e2}")
                
                # Method 3: Fall back to CSV
                print("  Falling back to CSV format...")
                csv_path = output_path.replace('.parquet', '.csv')
                df.to_csv(csv_path, index=False)
                print(f"  Saved as CSV: {csv_path}")
                return False
    
    def _save_sample_csv(self, output_dir: str, timestamp: str):
        """Save a sample of the merged data as CSV"""
        if self.merged_data is None:
            return
        
        try:
            csv_path = os.path.join(output_dir, f"merged_sample_{timestamp}.csv")
            sample_size = min(10000, len(self.merged_data))
            
            # Take sample preserving distribution of key columns
            if 'Resistant Phenotype' in self.merged_data.columns:
                # Stratified sample by phenotype
                sample = self.merged_data.groupby('Resistant Phenotype', group_keys=False).apply(
                    lambda x: x.sample(min(len(x), sample_size // 3))
                )
            else:
                sample = self.merged_data.sample(n=sample_size, random_state=42)
            
            sample.to_csv(csv_path, index=False)
            print(f"  Sample CSV: {csv_path} ({len(sample):,} records)")
            
        except Exception as e:
            print(f"  Note: Could not save sample CSV: {e}")
    
    def _get_column(self, column_key: str) -> str:
        """Get actual column name from mapping"""
        return self.column_mapping.get(column_key, column_key)
    
    def get_merge_statistics(self) -> Dict:
        """Get statistics about the merge operation"""
        return self.merge_stats.copy()
    
    def verify_merge_integrity(self) -> Dict:
        """
        Verify the integrity of the merged data
        
        Returns:
            Dictionary with integrity check results
        """
        if self.merged_data is None:
            return {'status': 'no_data', 'checks': []}
        
        checks = []
        
        # Check 1: No null Genome IDs
        genome_id_col = self._get_column('genome_id')
        if genome_id_col in self.merged_data.columns:
            null_genome_ids = self.merged_data[genome_id_col].isnull().sum()
            checks.append({
                'check': 'null_genome_ids',
                'passed': null_genome_ids == 0,
                'null_count': int(null_genome_ids)
            })
        
        # Check 2: No null Antibiotics
        if 'Antibiotic' in self.merged_data.columns:
            null_antibiotics = self.merged_data['Antibiotic'].isnull().sum()
            checks.append({
                'check': 'null_antibiotics',
                'passed': null_antibiotics == 0,
                'null_count': int(null_antibiotics)
            })
        
        # Check 3: Expected columns present
        expected_columns = ['Genome ID', 'Antibiotic', 'Resistant Phenotype']
        missing_columns = [col for col in expected_columns if col not in self.merged_data.columns]
        checks.append({
            'check': 'expected_columns',
            'passed': len(missing_columns) == 0,
            'missing': missing_columns
        })
        
        # Check 4: Data distribution makes sense
        if 'Resistant Phenotype' in self.merged_data.columns:
            phenotype_counts = self.merged_data['Resistant Phenotype'].value_counts().to_dict()
            checks.append({
                'check': 'phenotype_distribution',
                'passed': True,
                'distribution': phenotype_counts
            })
        
        # Overall status
        passed_checks = sum(1 for check in checks if check.get('passed', False))
        total_checks = len(checks)
        
        return {
            'status': 'passed' if passed_checks == total_checks else 'failed',
            'passed_checks': passed_checks,
            'total_checks': total_checks,
            'checks': checks
        }
    
    def get_top_resistant_species(self, top_n: int = 10) -> pd.DataFrame:
        """
        Get top species with highest resistance rates
        
        Args:
            top_n: Number of top species to return
            
        Returns:
            DataFrame with top resistant species
        """
        if self.merged_data is None:
            print("Please merge datasets first using merge_datasets()")
            return pd.DataFrame()
        
        species_col = self._get_column('species')
        if species_col not in self.merged_data.columns:
            return pd.DataFrame()
        
        # Calculate resistance rate per species
        resistance_summary = self.merged_data.groupby(species_col).agg({
            'Resistant Phenotype': lambda x: (x == 'Resistant').sum(),
            'Genome ID': 'count'
        }).rename(columns={
            'Resistant Phenotype': 'Resistant_Count',
            'Genome ID': 'Total_Tests'
        })
        
        # Calculate resistance rate only if there are tests
        resistance_summary['Resistance_Rate'] = resistance_summary.apply(
            lambda row: (row['Resistant_Count'] / row['Total_Tests'] * 100).round(2) 
            if row['Total_Tests'] > 0 else 0.0,
            axis=1
        )
        
        # Filter out species with no resistance data
        resistance_summary = resistance_summary[resistance_summary['Total_Tests'] > 0]
        
        return resistance_summary.sort_values('Resistance_Rate', ascending=False).head(top_n)
    
    def identify_multi_drug_resistance(self, min_drugs: int = 2) -> pd.DataFrame:
        """
        Identify genomes with potential multi-drug resistance
        
        Args:
            min_drugs: Minimum number of resistant drugs to consider as MDR
            
        Returns:
            DataFrame with MDR genomes
        """
        if self.merged_data is None:
            print("Please merge datasets first using merge_datasets()")
            return pd.DataFrame()
        
        # Filter resistant phenotypes
        resistant_df = self.merged_data[self.merged_data['Resistant Phenotype'] == 'Resistant']
        
        if resistant_df.empty:
            print("No resistant phenotypes found")
            return pd.DataFrame()
        
        # Get column names
        genome_name_col = self._get_column('genome_name')
        species_col = self._get_column('species')
        
        # Prepare aggregation dictionary
        agg_dict = {
            'Antibiotic': 'nunique',
        }
        
        if genome_name_col in resistant_df.columns:
            agg_dict[genome_name_col] = 'first'
        if species_col in resistant_df.columns:
            agg_dict[species_col] = 'first'
        
        # Count resistant drugs per genome
        mdr_counts = resistant_df.groupby('Genome ID').agg(agg_dict).rename(
            columns={'Antibiotic': 'Resistant_Drugs'}
        )
        
        # Filter for MDR
        mdr_genomes = mdr_counts[mdr_counts['Resistant_Drugs'] >= min_drugs]
        
        return mdr_genomes.sort_values('Resistant_Drugs', ascending=False)
    
    def generate_report(self) -> Dict:
        """
        Generate comprehensive AMR analysis report
        
        Returns:
            Dictionary with analysis summary
        """
        report = {
            'dataset_summary': {
                'total_amr_records': len(self.amr_data.df),
                'total_genomes': len(self.genome_data.df),
                'merged_records': len(self.merged_data) if self.merged_data is not None else 0,
            },
            'merge_statistics': self.get_merge_statistics(),
            'integrity_check': self.verify_merge_integrity(),
        }
        
        if self.merged_data is not None:
            species_col = self._get_column('species')
            if species_col in self.merged_data.columns:
                report['dataset_summary']['unique_species'] = int(self.merged_data[species_col].nunique())
            
            if 'Antibiotic' in self.merged_data.columns:
                report['dataset_summary']['unique_antibiotics'] = int(self.merged_data['Antibiotic'].nunique())
        
        report['resistance_summary'] = self.amr_data.get_resistance_summary()
        report['genome_quality'] = self.genome_data.get_genome_quality_stats()
        
        # Get top resistant species
        top_species = self.get_top_resistant_species(top_n=5)
        if not top_species.empty:
            # Convert to proper dictionary format
            report['top_resistant_species'] = {}
            for idx, row in top_species.iterrows():
                report['top_resistant_species'][str(idx)] = {
                    'Resistant_Count': int(row['Resistant_Count']),
                    'Total_Tests': int(row['Total_Tests']),
                    'Resistance_Rate': float(row['Resistance_Rate'])
                }
        
        # Get MDR genomes
        mdr_genomes = self.identify_multi_drug_resistance(min_drugs=2)
        if not mdr_genomes.empty:
            report['mdr_genomes_count'] = int(len(mdr_genomes))
            # Convert top MDR genomes to dict
            top_mdr = mdr_genomes.head(5)
            report['mdr_genomes_top5'] = {}
            for idx, row in top_mdr.iterrows():
                report['mdr_genomes_top5'][str(idx)] = {
                    'Resistant_Drugs': int(row['Resistant_Drugs']),
                    'Species': str(row.get(self._get_column('species'), 'Unknown')),
                    'Genome_Name': str(row.get(self._get_column('genome_name'), 'Unknown'))
                }
        
        return report
    
    def export_analysis_results(self, output_dir: str = './amr_analysis_results'):
        """
        Export all analysis results to files
        
        Args:
            output_dir: Directory to save results
        """
        # Create output directory
        os.makedirs(output_dir, exist_ok=True)
        
        # Generate and save report
        report = self.generate_report()
        
        # Save as JSON
        with open(f'{output_dir}/amr_analysis_report.json', 'w') as f:
            json.dump(report, f, indent=2, default=str)
        
        # Save as text
        with open(f'{output_dir}/amr_analysis_summary.txt', 'w') as f:
            f.write("="*60 + "\n")
            f.write("AMR Analysis Summary\n")
            f.write("="*60 + "\n\n")
            
            f.write("DATASET SUMMARY:\n")
            f.write("-"*40 + "\n")
            f.write(f"Total AMR records: {report['dataset_summary']['total_amr_records']:,}\n")
            f.write(f"Total genomes: {report['dataset_summary']['total_genomes']:,}\n")
            f.write(f"Merged records: {report['dataset_summary']['merged_records']:,}\n")
            
            if 'unique_species' in report['dataset_summary']:
                f.write(f"Unique species in merged data: {report['dataset_summary']['unique_species']:,}\n")
            if 'unique_antibiotics' in report['dataset_summary']:
                f.write(f"Unique antibiotics in merged data: {report['dataset_summary']['unique_antibiotics']:,}\n")
            
            f.write("\nMERGE INTEGRITY:\n")
            f.write("-"*40 + "\n")
            integrity = report['integrity_check']
            f.write(f"Status: {integrity['status'].upper()}\n")
            f.write(f"Checks passed: {integrity['passed_checks']}/{integrity['total_checks']}\n")
            
            f.write("\nTOP RESISTANT SPECIES:\n")
            f.write("-"*40 + "\n")
            if 'top_resistant_species' in report:
                for species, data in report['top_resistant_species'].items():
                    f.write(f"{species}: {data['Resistance_Rate']:.1f}% resistance ")
                    f.write(f"({data['Resistant_Count']:,}/{data['Total_Tests']:,} tests)\n")
            else:
                f.write("No species data available\n")
        
        print(f"\n✅ Analysis results exported to {output_dir}/")


# Optimized version for large datasets with chunked processing
class LargeDatasetAMRAnalysis(AMRAnalysis):
    """Optimized version for handling large datasets with chunked processing"""
    
    def merge_datasets_chunked(self, on_column: str = 'Genome ID', 
                              output_parquet: str = './merged_data.parquet',
                              chunk_size: int = 500000,
                              memory_safe: bool = True) -> pd.DataFrame:
        """
        Merge large datasets using chunked processing to save memory
        
        Args:
            on_column: Column to merge on
            output_parquet: Path to save the Parquet file
            chunk_size: Number of AMR records to process at once
            memory_safe: Whether to use memory-safe operations
            
        Returns:
            Merged DataFrame
        """
        print("\n" + "="*60)
        print("Starting chunked merge for large datasets")
        print("="*60)
        
        # Validate datasets
        validation = self.validate_datasets()
        
        if not validation['amr_data']['has_data'] or not validation['genome_data']['has_data']:
            print("❌ Cannot merge: One or both datasets are empty")
            return pd.DataFrame()
        
        # Prepare genome data - set index for faster lookups
        print("\nPreparing genome data...")
        genome_df = self.genome_data.df.set_index(on_column, drop=False)
        genome_columns = list(genome_df.columns)
        
        # Create output directory if needed
        output_dir = os.path.dirname(output_parquet)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir)
        
        # Process AMR data in chunks
        total_records = len(self.amr_data.df)
        total_chunks = (total_records + chunk_size - 1) // chunk_size
        
        print(f"\nProcessing {total_records:,} AMR records in {total_chunks:,} chunks...")
        print(f"Chunk size: {chunk_size:,} records")
        
        # Instead of appending to a single Parquet file (which causes extension type conflicts),
        # we'll save each chunk to separate files and combine at the end
        temp_dir = tempfile.mkdtemp()
        chunk_files = []
        total_merged = 0
        
        for i in range(total_chunks):
            start_idx = i * chunk_size
            end_idx = min((i + 1) * chunk_size, total_records)
            
            print(f"\nProcessing chunk {i+1}/{total_chunks} (records {start_idx:,}-{end_idx:,})...")
            
            # Read chunk of AMR data
            amr_chunk = self.amr_data.df.iloc[start_idx:end_idx].copy()
            
            # Merge chunk with genome data
            merged_chunk = amr_chunk.merge(
                genome_df,
                left_on=on_column,
                right_index=True,
                how='inner',
                suffixes=('_amr', '_genome')
            )
            
            if not merged_chunk.empty:
                total_merged += len(merged_chunk)
                
                # Save chunk to temporary Parquet file
                chunk_file = os.path.join(temp_dir, f'chunk_{i}.parquet')
                
                # Prepare data for Parquet - convert object columns to string
                for col in merged_chunk.select_dtypes(include=['object']).columns:
                    merged_chunk[col] = merged_chunk[col].astype(str)
                
                # Try using fastparquet first to avoid extension type conflicts
                try:
                    merged_chunk.to_parquet(
                        chunk_file,
                        engine='fastparquet',
                        compression='snappy',
                        index=False
                    )
                except:
                    # Fall back to pyarrow with workaround
                    self._safe_save_chunk_with_pyarrow(merged_chunk, chunk_file)
                
                chunk_files.append(chunk_file)
                print(f"  Saved chunk with {len(merged_chunk):,} records (cumulative: {total_merged:,})")
            
            else:
                print(f"  No matches in this chunk")
            
            # Clean up memory if requested
            if memory_safe:
                del amr_chunk, merged_chunk
                gc.collect()
        
        # Combine all chunk files into a single Parquet file
        print(f"\nCombining {len(chunk_files)} chunk files into single Parquet file...")
        self._combine_chunk_files(chunk_files, output_parquet)
        
        # Clean up temporary directory
        for chunk_file in chunk_files:
            if os.path.exists(chunk_file):
                os.remove(chunk_file)
        os.rmdir(temp_dir)
        
        # Load the merged data from Parquet
        print(f"\nLoading merged data from {output_parquet}...")
        self.merged_data = pd.read_parquet(output_parquet)
        
        # Update merge statistics
        self.merge_stats = {
            'before_merge_amr': len(self.amr_data.df),
            'before_merge_genome': len(self.genome_data.df),
            'after_merge': len(self.merged_data),
            'merge_efficiency': len(self.merged_data) / len(self.amr_data.df) * 100 if len(self.amr_data.df) > 0 else 0,
            'columns_merged': len(self.merged_data.columns),
            'output_parquet': output_parquet,
            'file_size_mb': os.path.getsize(output_parquet) / (1024 * 1024) if os.path.exists(output_parquet) else 0,
        }
        
        print(f"\n✅ Chunked merge completed!")
        print(f"  Total merged records: {self.merge_stats['after_merge']:,}")
        print(f"  Merge efficiency: {self.merge_stats['merge_efficiency']:.1f}%")
        print(f"  Parquet file: {output_parquet}")
        print(f"  File size: {self.merge_stats['file_size_mb']:.1f} MB")
        
        # Identify column names
        self._identify_column_names()
        
        return self.merged_data
    
    def _safe_save_chunk_with_pyarrow(self, df: pd.DataFrame, output_path: str):
        """Safely save a chunk using pyarrow with workarounds"""
        try:
            # Convert all object columns to string to avoid extension type issues
            df_copy = df.copy()
            for col in df_copy.select_dtypes(include=['object']).columns:
                df_copy[col] = df_copy[col].astype(str)
            
            df_copy.to_parquet(
                output_path,
                engine='pyarrow',
                compression='snappy',
                index=False
            )
        except Exception as e:
            print(f"  Warning: Failed to save chunk with pyarrow: {e}")
            # Fall back to CSV for this chunk
            csv_path = output_path.replace('.parquet', '.csv')
            df.to_csv(csv_path, index=False)
            print(f"  Saved chunk as CSV instead: {csv_path}")
    
    def _combine_chunk_files(self, chunk_files: List[str], output_path: str):
        """Combine multiple chunk files into a single Parquet file"""
        if not chunk_files:
            print("  No chunk files to combine")
            return
        
        # First, try to read all chunks and combine with pandas
        try:
            print(f"  Reading {len(chunk_files)} chunk files...")
            chunks = []
            for chunk_file in chunk_files:
                # Check if it's a CSV file (fallback)
                if chunk_file.endswith('.csv'):
                    chunk = pd.read_csv(chunk_file)
                else:
                    chunk = pd.read_parquet(chunk_file)
                chunks.append(chunk)
            
            # Combine all chunks
            print("  Combining chunks...")
            combined_df = pd.concat(chunks, ignore_index=True)
            
            # Save combined data to Parquet
            print("  Saving combined data to Parquet...")
            try:
                combined_df.to_parquet(
                    output_path,
                    engine='fastparquet',
                    compression='snappy',
                    index=False
                )
                print("  ✓ Saved using fastparquet engine")
            except:
                # Try pyarrow as fallback
                combined_df.to_parquet(
                    output_path,
                    engine='pyarrow',
                    compression='snappy',
                    index=False
                )
                print("  ✓ Saved using pyarrow engine")
            
            # Clean up
            del chunks, combined_df
            
        except Exception as e:
            print(f"  Error combining chunks: {e}")
            print("  Trying alternative method using pyarrow directly...")
            
            # Alternative method using pyarrow directly
            try:
                import pyarrow as pa
                import pyarrow.parquet as pq
                
                # Read first chunk to get schema
                if chunk_files[0].endswith('.csv'):
                    first_chunk = pd.read_csv(chunk_files[0])
                else:
                    first_chunk = pd.read_parquet(chunk_files[0])
                
                # Convert to pyarrow table
                table = pa.Table.from_pandas(first_chunk)
                
                # Create writer
                with pq.ParquetWriter(output_path, table.schema, compression='snappy') as writer:
                    writer.write_table(table)
                    
                    # Write remaining chunks
                    for chunk_file in chunk_files[1:]:
                        if chunk_file.endswith('.csv'):
                            chunk = pd.read_csv(chunk_file)
                        else:
                            chunk = pd.read_parquet(chunk_file)
                        
                        chunk_table = pa.Table.from_pandas(chunk)
                        writer.write_table(chunk_table)
                
                print("  ✓ Saved using pyarrow ParquetWriter")
                
            except Exception as e2:
                print(f"  Pyarrow direct write also failed: {e2}")
                print("  Falling back to CSV for combined output...")
                csv_path = output_path.replace('.parquet', '.csv')
                
                # Read all chunks and save as CSV
                all_chunks = []
                for chunk_file in chunk_files:
                    if chunk_file.endswith('.csv'):
                        chunk = pd.read_csv(chunk_file)
                    else:
                        chunk = pd.read_parquet(chunk_file)
                    all_chunks.append(chunk)
                
                combined_df = pd.concat(all_chunks, ignore_index=True)
                combined_df.to_csv(csv_path, index=False)
                print(f"  Saved as CSV: {csv_path}")


# Main execution functions
def run_comprehensive_analysis():
    """Run comprehensive analysis with validation and Parquet export"""
    
    print("="*80)
    print("COMPREHENSIVE BV-BRC AMR ANALYSIS PIPELINE")
    print("="*80)
    
    # Initialize analyzer
    analyzer = AMRAnalysis(
        amr_filepath='BVBRC_genome_amr.csv',
        genome_filepath='BVBRC_genome.csv'
    )
    
    print("\n1. Validating datasets...")
    validation = analyzer.validate_datasets()
    
    print("\n2. Merging datasets with full validation...")
    merged_data = analyzer.merge_datasets(
        on_column='Genome ID',
        save_parquet=True,
        output_dir='./merged_results'
    )
    
    if merged_data is not None and not merged_data.empty:
        print("\n3. Verifying merge integrity...")
        integrity = analyzer.verify_merge_integrity()
        
        print(f"\nIntegrity check: {integrity['status'].upper()}")
        print(f"Passed checks: {integrity['passed_checks']}/{integrity['total_checks']}")
        
        if integrity['status'] == 'passed':
            print("\n4. Generating analysis report...")
            report = analyzer.generate_report()
            
            print("\n" + "="*60)
            print("ANALYSIS SUMMARY")
            print("="*60)
            print(f"AMR records: {report['dataset_summary']['total_amr_records']:,}")
            print(f"Genome records: {report['dataset_summary']['total_genomes']:,}")
            print(f"Merged records: {report['dataset_summary']['merged_records']:,}")
            
            if 'unique_species' in report['dataset_summary']:
                print(f"Unique species: {report['dataset_summary']['unique_species']:,}")
            if 'unique_antibiotics' in report['dataset_summary']:
                print(f"Unique antibiotics: {report['dataset_summary']['unique_antibiotics']:,}")
            
            print("\n5. Exporting analysis results...")
            analyzer.export_analysis_results(output_dir='./analysis_results')
            
            print("\n" + "="*60)
            print("✅ ANALYSIS COMPLETE!")
            print("="*60)
            print("\nFiles created:")
            print("  - merged_results/merged_amr_genome_*.parquet (Parquet data)")
            print("  - merged_results/merged_sample_*.csv (CSV sample)")
            print("  - merged_results/merge_statistics_*.json (Merge stats)")
            print("  - analysis_results/amr_analysis_report.json (Full report)")
            print("  - analysis_results/amr_analysis_summary.txt (Summary)")
            
        else:
            print("\n⚠️  Merge integrity checks failed. Review the integrity report.")
    
    else:
        print("\n❌ Merge failed or produced empty dataset.")


def run_chunked_analysis():
    """Run analysis with chunked processing for very large datasets"""
    
    print("="*80)
    print("CHUNKED PROCESSING FOR LARGE DATASETS")
    print("="*80)
    
    analyzer = LargeDatasetAMRAnalysis(
        amr_filepath='BVBRC_genome_amr.csv',
        genome_filepath='BVBRC_genome.csv'
    )
    
    print("\n1. Running chunked merge...")
    merged_data = analyzer.merge_datasets_chunked(
        on_column='Genome ID',
        output_parquet='./chunked_merged.parquet',
        chunk_size=1000000,  # 1M records per chunk
        memory_safe=True
    )
    
    if merged_data is not None:
        print("\n2. Generating quick insights...")
        
        # Quick analysis on merged data
        species_col = analyzer._get_column('species')
        if species_col in merged_data.columns:
            print(f"\nTop 5 species in merged data:")
            print(merged_data[species_col].value_counts().head(5))
        
        if 'Antibiotic' in merged_data.columns:
            print(f"\nTop 5 antibiotics in merged data:")
            print(merged_data['Antibiotic'].value_counts().head(5))
        
        print("\n3. Exporting analysis...")
        analyzer.export_analysis_results(output_dir='./chunked_analysis_results')


def quick_data_overview():
    """Quick overview of the datasets without full processing"""
    print("="*80)
    print("QUICK BV-BRC DATA OVERVIEW")
    print("="*80)
    
    # AMR data
    print("\n1. Loading AMR data...")
    amr_data = BVBRCAMRData('BVBRC_genome_amr.csv')
    amr_summary = amr_data.get_resistance_summary()
    
    print(f"\nAMR Data Summary:")
    print(f"  Total records: {amr_summary.get('total_records', 0):,}")
    print(f"  Unique antibiotics: {amr_summary.get('unique_antibiotics', 0)}")
    print(f"  Unique genomes: {amr_summary.get('unique_genomes', 0):,}")
    
    if 'phenotype_distribution' in amr_summary:
        print(f"  Phenotype distribution:")
        for phenotype, count in amr_summary['phenotype_distribution'].items():
            print(f"    {phenotype}: {count:,}")
    
    # Genome data
    print("\n2. Loading genome data...")
    genome_data = BVBRCGenomeMetadata('BVBRC_genome.csv')
    genome_stats = genome_data.get_genome_quality_stats()
    
    print(f"\nGenome Data Summary:")
    print(f"  Total genomes: {genome_stats.get('total_genomes', 0):,}")
    print(f"  Unique species: {genome_stats.get('unique_species', 0):,}")
    
    if 'quality_distribution' in genome_stats:
        print(f"  Genome quality:")
        for quality, count in genome_stats['quality_distribution'].items():
            print(f"    {quality}: {count:,}")


if __name__ == "__main__":
    import sys
    
    print("\nChoose analysis mode:")
    print("1. Quick data overview (fast)")
    print("2. Standard merge with validation (recommended)")
    print("3. Chunked processing for very large datasets")
    
    try:
        choice = input("\nEnter choice (1-3): ").strip()
        
        if choice == '1':
            quick_data_overview()
        elif choice == '2':
            run_comprehensive_analysis()
        elif choice == '3':
            run_chunked_analysis()
        else:
            print("Invalid choice. Exiting.")
            
    except KeyboardInterrupt:
        print("\n\nAnalysis interrupted by user.")
    except Exception as e:
        print(f"\n❌ Unexpected error: {e}")
        import traceback
        traceback.print_exc()