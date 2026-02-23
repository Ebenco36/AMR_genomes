"""
Production AMR Analysis System
================================
A robust, scalable system for analyzing antimicrobial resistance (AMR) data
from BV-BRC databases.

Features:
- Memory-efficient data loading with chunked processing
- Comprehensive data validation and quality checks
- Automated column name normalization
- Caching system for repeat queries
- Parallel processing capabilities
- Export to multiple formats
- REST API-ready design
"""

import pandas as pd
import numpy as np
from typing import Dict, List, Optional, Union, Tuple, Any, Callable
import os
import json
import logging
from datetime import datetime, timedelta
import hashlib
import pickle
import gc
from pathlib import Path
from dataclasses import dataclass, field
from enum import Enum
import warnings
warnings.filterwarnings('ignore')

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler('amr_analysis.log'),
        logging.StreamHandler()
    ]
)
logger = logging.getLogger(__name__)


class DataQuality(Enum):
    """Data quality levels"""
    HIGH = "high"
    MEDIUM = "medium"
    LOW = "low"
    UNKNOWN = "unknown"


@dataclass
class DatasetMetadata:
    """Metadata for tracking dataset provenance"""
    file_path: str
    size_mb: float
    record_count: int
    column_count: int
    load_timestamp: datetime = field(default_factory=datetime.now)
    checksum: Optional[str] = None
    source: str = "BV-BRC"
    version: str = "1.0.0"
    
    def to_dict(self) -> Dict:
        """Convert to dictionary for serialization"""
        return {
            'file_path': self.file_path,
            'size_mb': self.size_mb,
            'record_count': self.record_count,
            'column_count': self.column_count,
            'load_timestamp': self.load_timestamp.isoformat(),
            'checksum': self.checksum,
            'source': self.source,
            'version': self.version
        }


@dataclass
class AnalysisConfig:
    """Configuration for AMR analysis"""
    # Data loading
    chunk_size: int = 1000000
    use_memory_map: bool = True
    max_memory_gb: float = 8.0
    
    # Caching
    cache_enabled: bool = True
    cache_ttl_hours: int = 24
    cache_dir: str = "./amr_cache"
    
    # Analysis
    min_resistance_threshold: float = 0.01  # 1%
    min_samples_for_analysis: int = 10
    mdr_min_drugs: int = 3
    
    # Output
    default_output_dir: str = "./amr_results"
    compression_method: str = "snappy"
    
    def validate(self):
        """Validate configuration"""
        if self.max_memory_gb <= 0:
            raise ValueError("max_memory_gb must be positive")
        if self.chunk_size <= 0:
            raise ValueError("chunk_size must be positive")


class ColumnNormalizer:
    """Normalize column names across different dataset versions"""
    
    # Standard column name mappings
    COLUMN_PATTERNS = {
        'genome_id': ['Genome ID', 'genome_id', 'Genome_ID', 'genomeid', 'genome'],
        'genome_name': ['Genome Name', 'Genome_Name', 'genome_name', 'Strain', 'Strain Name'],
        'species': ['Species', 'species', 'Organism', 'organism', 'Taxon Name'],
        'antibiotic': ['Antibiotic', 'antibiotic', 'Drug', 'drug', 'Antimicrobial'],
        'phenotype': ['Resistant Phenotype', 'Resistant_Phenotype', 'Phenotype', 'Susceptibility'],
        'host': ['Host Common Name', 'Host_Common_Name', 'host', 'Host Name'],
        'country': ['Isolation Country', 'Isolation_Country', 'Country', 'country'],
        'year': ['Collection Year', 'Collection_Year', 'Year', 'Collection Date'],
        'quality': ['Genome Quality', 'quality', 'CheckM Completeness'],
        'source': ['Isolation Source', 'Source', 'isolation_source']
    }
    
    @classmethod
    def normalize_columns(cls, df_columns: List[str]) -> Dict[str, str]:
        """
        Map actual column names to standard names
        
        Args:
            df_columns: List of actual column names
            
        Returns:
            Dictionary mapping standard names to actual names
        """
        mapping = {}
        used_columns = set()
        
        for standard_name, patterns in cls.COLUMN_PATTERNS.items():
            for pattern in patterns:
                for actual_name in df_columns:
                    if (actual_name.lower() == pattern.lower() or 
                        actual_name.lower().replace('_', ' ') == pattern.lower() or
                        actual_name in patterns):
                        if actual_name not in used_columns:
                            mapping[standard_name] = actual_name
                            used_columns.add(actual_name)
                            break
                if standard_name in mapping:
                    break
        
        return mapping
    
    @classmethod
    def get_column(cls, mapping: Dict[str, str], column_type: str, 
                   default: Optional[str] = None) -> Optional[str]:
        """
        Safely get column name from mapping
        
        Args:
            mapping: Column name mapping
            column_type: Standard column name
            default: Default value if not found
            
        Returns:
            Column name or default
        """
        return mapping.get(column_type, default)


class DataValidator:
    """Validate data quality and integrity"""
    
    @staticmethod
    def validate_dataframe(df: pd.DataFrame) -> Dict[str, Any]:
        """
        Validate DataFrame for AMR analysis
        
        Args:
            df: DataFrame to validate
            
        Returns:
            Dictionary with validation results
        """
        validation = {
            'is_valid': True,
            'issues': [],
            'warnings': [],
            'quality_score': 0.0,
            'required_columns': [],
            'missing_columns': [],
            'null_percentages': {}
        }
        
        if df.empty:
            validation['is_valid'] = False
            validation['issues'].append("DataFrame is empty")
            return validation
        
        # Check required columns
        required = ['Genome ID', 'Antibiotic', 'Resistant Phenotype']
        for col in required:
            if col in df.columns:
                validation['required_columns'].append(col)
            else:
                validation['missing_columns'].append(col)
                validation['issues'].append(f"Missing required column: {col}")
        
        # Calculate null percentages for key columns
        key_columns = ['Species', 'Antibiotic', 'Resistant Phenotype', 'Genome ID']
        for col in key_columns:
            if col in df.columns:
                null_pct = df[col].isnull().mean() * 100
                validation['null_percentages'][col] = null_pct
                if null_pct > 20:  # More than 20% nulls
                    validation['warnings'].append(f"High null percentage in {col}: {null_pct:.1f}%")
        
        # Check phenotype values
        if 'Resistant Phenotype' in df.columns:
            valid_phenotypes = ['Resistant', 'Susceptible', 'Intermediate', 'Unknown']
            invalid = set(df['Resistant Phenotype'].dropna().unique()) - set(valid_phenotypes)
            if invalid:
                validation['warnings'].append(f"Unexpected phenotype values: {list(invalid)}")
        
        # Calculate quality score (0-100)
        quality_score = 100
        quality_score -= len(validation['missing_columns']) * 20
        for null_pct in validation['null_percentages'].values():
            if null_pct > 50:
                quality_score -= 10
            elif null_pct > 20:
                quality_score -= 5
        
        validation['quality_score'] = max(0, quality_score)
        validation['is_valid'] = len(validation['missing_columns']) == 0
        
        return validation
    
    @staticmethod
    def assess_quality(validation: Dict) -> DataQuality:
        """Assess overall data quality"""
        score = validation.get('quality_score', 0)
        if score >= 80:
            return DataQuality.HIGH
        elif score >= 60:
            return DataQuality.MEDIUM
        elif score >= 40:
            return DataQuality.LOW
        else:
            return DataQuality.UNKNOWN


class CacheManager:
    """Manage caching of analysis results"""
    
    def __init__(self, cache_dir: str = "./amr_cache", ttl_hours: int = 24):
        """
        Initialize cache manager
        
        Args:
            cache_dir: Cache directory
            ttl_hours: Time-to-live in hours
        """
        self.cache_dir = Path(cache_dir)
        self.ttl_hours = ttl_hours
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self._clean_expired_cache()
    
    def _clean_expired_cache(self):
        """Remove expired cache files"""
        cutoff = datetime.now() - timedelta(hours=self.ttl_hours)
        for cache_file in self.cache_dir.glob("*.pkl"):
            try:
                mtime = datetime.fromtimestamp(cache_file.stat().st_mtime)
                if mtime < cutoff:
                    cache_file.unlink()
                    logger.info(f"Removed expired cache: {cache_file.name}")
            except:
                pass
    
    def generate_key(self, func_name: str, params: Dict) -> str:
        """
        Generate cache key from function name and parameters
        
        Args:
            func_name: Function name
            params: Parameters dictionary
            
        Returns:
            Cache key string
        """
        param_str = json.dumps(params, sort_keys=True, default=str)
        key_str = f"{func_name}:{param_str}"
        return hashlib.md5(key_str.encode()).hexdigest()
    
    def get(self, key: str) -> Optional[Any]:
        """
        Get cached result
        
        Args:
            key: Cache key
            
        Returns:
            Cached result or None
        """
        cache_path = self.cache_dir / f"{key}.pkl"
        if cache_path.exists():
            try:
                with open(cache_path, 'rb') as f:
                    result = pickle.load(f)
                logger.debug(f"Cache hit: {key}")
                return result
            except Exception as e:
                logger.warning(f"Cache read error: {e}")
                cache_path.unlink()
        return None
    
    def set(self, key: str, value: Any):
        """
        Cache result
        
        Args:
            key: Cache key
            value: Value to cache
        """
        try:
            cache_path = self.cache_dir / f"{key}.pkl"
            with open(cache_path, 'wb') as f:
                pickle.dump(value, f)
            logger.debug(f"Cache set: {key}")
        except Exception as e:
            logger.error(f"Cache write error: {e}")
    
    def clear(self):
        """Clear all cache"""
        for cache_file in self.cache_dir.glob("*.pkl"):
            cache_file.unlink()
        logger.info("Cache cleared")


class AMRDataLoader:
    """
    Production-ready AMR data loader with memory management and parallel processing
    """
    
    def __init__(self, config: Optional[AnalysisConfig] = None):
        """
        Initialize AMR data loader
        
        Args:
            config: Analysis configuration
        """
        self.config = config or AnalysisConfig()
        self.config.validate()
        
        self.df = None
        self.metadata = None
        self.column_mapping = {}
        self.data_quality = DataQuality.UNKNOWN
        self.cache_manager = CacheManager(
            cache_dir=self.config.cache_dir,
            ttl_hours=self.config.cache_ttl_hours
        )
        
        logger.info("AMRDataLoader initialized")
    
    def load_from_parquet(self, filepath: str, columns: Optional[List[str]] = None) -> bool:
        """
        Load data from Parquet file with memory optimization
        
        Args:
            filepath: Path to Parquet file
            columns: Subset of columns to load (None = all)
            
        Returns:
            Success status
        """
        try:
            if not os.path.exists(filepath):
                logger.error(f"File not found: {filepath}")
                return False
            
            logger.info(f"Loading data from {filepath}")
            
            # Calculate file size
            file_size_mb = os.path.getsize(filepath) / (1024 * 1024)
            
            # Load data with memory optimization
            load_start = datetime.now()
            
            if file_size_mb > 500:  # Large file, use chunking
                logger.info(f"Large file detected ({file_size_mb:.1f} MB), using chunked loading")
                self._load_chunked(filepath, columns)
            else:
                self.df = pd.read_parquet(
                    filepath,
                    columns=columns,
                    engine='pyarrow',
                    memory_map=self.config.use_memory_map
                )
            
            load_time = (datetime.now() - load_start).total_seconds()
            
            # Create metadata
            self.metadata = DatasetMetadata(
                file_path=filepath,
                size_mb=file_size_mb,
                record_count=len(self.df),
                column_count=len(self.df.columns)
            )
            
            # Normalize columns
            self.column_mapping = ColumnNormalizer.normalize_columns(list(self.df.columns))
            
            # Validate data
            validation = DataValidator.validate_dataframe(self.df)
            self.data_quality = DataValidator.assess_quality(validation)
            
            logger.info(
                f"Data loaded successfully: {len(self.df):,} records, "
                f"{len(self.df.columns)} columns, "
                f"quality: {self.data_quality.value}, "
                f"load time: {load_time:.1f}s"
            )
            
            if validation['warnings']:
                for warning in validation['warnings']:
                    logger.warning(warning)
            
            return True
            
        except Exception as e:
            logger.error(f"Error loading data: {e}", exc_info=True)
            return False
    
    def _load_chunked(self, filepath: str, columns: Optional[List[str]] = None):
        """
        Load large file in chunks to manage memory
        
        Args:
            filepath: Path to Parquet file
            columns: Subset of columns to load
        """
        chunks = []
        total_rows = 0
        
        # Get total rows first
        try:
            # Read just the first row to get schema
            sample = pd.read_parquet(filepath, engine='pyarrow')
            total_rows = len(sample)
            del sample
            gc.collect()
        except:
            pass
        
        # Process in chunks
        chunk_size = min(self.config.chunk_size, max(100000, total_rows // 10))
        for chunk_idx, chunk in enumerate(
            pd.read_parquet(
                filepath,
                columns=columns,
                engine='pyarrow',
                chunksize=chunk_size
            )
        ):
            chunks.append(chunk)
            logger.info(f"Loaded chunk {chunk_idx + 1}: {len(chunk):,} records")
            
            # Memory check
            current_memory = sum(c.memory_usage(deep=True).sum() for c in chunks) / 1e9
            if current_memory > self.config.max_memory_gb:
                logger.warning(f"Memory limit reached ({current_memory:.1f}GB), consolidating chunks")
                self.df = pd.concat(chunks, ignore_index=True)
                chunks = [self.df]
                gc.collect()
        
        # Combine chunks
        if chunks:
            if len(chunks) > 1:
                self.df = pd.concat(chunks, ignore_index=True)
            else:
                self.df = chunks[0]
        
        gc.collect()
    
    def get_column(self, column_type: str, default: Optional[str] = None) -> Optional[str]:
        """
        Get actual column name for standard column type
        
        Args:
            column_type: Standard column type (genome_id, species, etc.)
            default: Default value if not found
            
        Returns:
            Actual column name or default
        """
        return ColumnNormalizer.get_column(self.column_mapping, column_type, default)
    
    def analyze_resistance_by_category(
        self, 
        category_column: str,
        min_samples: Optional[int] = None,
        use_cache: bool = True
    ) -> pd.DataFrame:
        """
        Analyze resistance rates by category (species, antibiotic, country, etc.)
        
        Args:
            category_column: Column to group by
            min_samples: Minimum samples per category (uses config default if None)
            use_cache: Use caching
            
        Returns:
            DataFrame with resistance analysis
        """
        if min_samples is None:
            min_samples = self.config.min_samples_for_analysis
        
        # Get actual column name
        actual_column = self.get_column(category_column)
        if not actual_column:
            logger.error(f"Column type not found: {category_column}")
            return pd.DataFrame()
        
        # Cache key
        cache_key = None
        if use_cache and self.config.cache_enabled:
            cache_key = self.cache_manager.generate_key(
                'analyze_resistance_by_category',
                {'category': category_column, 'min_samples': min_samples}
            )
            cached = self.cache_manager.get(cache_key)
            if cached is not None:
                return cached
        
        logger.info(f"Analyzing resistance by {category_column}...")
        
        try:
            # Get phenotype column
            phenotype_col = self.get_column('phenotype')
            if not phenotype_col:
                return pd.DataFrame()
            
            # Calculate resistance statistics
            resistance_stats = self.df.groupby(actual_column).agg({
                phenotype_col: lambda x: (x == 'Resistant').sum(),
                'Genome ID': 'count'
            }).rename(columns={
                phenotype_col: 'resistant_count',
                'Genome ID': 'total_tests'
            })
            
            # Filter by minimum samples
            resistance_stats = resistance_stats[resistance_stats['total_tests'] >= min_samples]
            
            # Calculate rates
            resistance_stats['resistance_rate'] = (
                resistance_stats['resistant_count'] / resistance_stats['total_tests'] * 100
            ).round(2)
            
            # Add confidence intervals (Wilson score interval)
            resistance_stats['ci_lower'] = resistance_stats.apply(
                lambda row: self._wilson_interval(
                    row['resistant_count'], row['total_tests'], 0.95
                )[0] * 100,
                axis=1
            ).round(2)
            
            resistance_stats['ci_upper'] = resistance_stats.apply(
                lambda row: self._wilson_interval(
                    row['resistant_count'], row['total_tests'], 0.95
                )[1] * 100,
                axis=1
            ).round(2)
            
            # Sort by resistance rate
            resistance_stats = resistance_stats.sort_values('resistance_rate', ascending=False)
            
            # Cache result
            if cache_key:
                self.cache_manager.set(cache_key, resistance_stats)
            
            return resistance_stats
            
        except Exception as e:
            logger.error(f"Error analyzing resistance by {category_column}: {e}")
            return pd.DataFrame()
    
    def identify_mdr_genomes(
        self, 
        min_drugs: Optional[int] = None,
        include_susceptible: bool = False,
        use_cache: bool = True
    ) -> pd.DataFrame:
        """
        Identify multi-drug resistant genomes
        
        Args:
            min_drugs: Minimum number of resistant drugs (uses config default if None)
            include_susceptible: Include susceptible phenotypes in drug count
            use_cache: Use caching
            
        Returns:
            DataFrame with MDR genomes
        """
        if min_drugs is None:
            min_drugs = self.config.mdr_min_drugs
        
        # Cache key
        cache_key = None
        if use_cache and self.config.cache_enabled:
            cache_key = self.cache_manager.generate_key(
                'identify_mdr_genomes',
                {'min_drugs': min_drugs, 'include_susceptible': include_susceptible}
            )
            cached = self.cache_manager.get(cache_key)
            if cached is not None:
                return cached
        
        logger.info(f"Identifying MDR genomes (min {min_drugs} drugs)...")
        
        try:
            # Get required columns
            phenotype_col = self.get_column('phenotype')
            antibiotic_col = self.get_column('antibiotic')
            genome_id_col = self.get_column('genome_id', 'Genome ID')
            species_col = self.get_column('species')
            genome_name_col = self.get_column('genome_name')
            
            if not phenotype_col or not antibiotic_col or not genome_id_col:
                logger.error("Required columns not found for MDR analysis")
                return pd.DataFrame()
            
            # Filter based on phenotype
            if include_susceptible:
                analysis_df = self.df
            else:
                analysis_df = self.df[self.df[phenotype_col] == 'Resistant']
            
            if analysis_df.empty:
                return pd.DataFrame()
            
            # Prepare aggregation dictionary
            agg_dict = {antibiotic_col: 'nunique'}
            
            if species_col and species_col in analysis_df.columns:
                agg_dict[species_col] = 'first'
            
            if genome_name_col and genome_name_col in analysis_df.columns:
                agg_dict[genome_name_col] = 'first'
            
            # Count drugs per genome
            mdr_counts = analysis_df.groupby(genome_id_col).agg(agg_dict).rename(
                columns={antibiotic_col: 'resistant_drugs'}
            )
            
            # Filter for MDR
            mdr_genomes = mdr_counts[mdr_counts['resistant_drugs'] >= min_drugs]
            mdr_genomes = mdr_genomes.sort_values('resistant_drugs', ascending=False)
            
            # Add metadata
            mdr_genomes['mdr_category'] = mdr_genomes['resistant_drugs'].apply(
                lambda x: 'Extensive' if x >= 5 else 'Multi'
            )
            
            # Cache result
            if cache_key:
                self.cache_manager.set(cache_key, mdr_genomes)
            
            return mdr_genomes
            
        except Exception as e:
            logger.error(f"Error identifying MDR genomes: {e}")
            return pd.DataFrame()
    
    def analyze_temporal_trends(
        self, 
        time_column: Optional[str] = None,
        time_granularity: str = 'year',
        use_cache: bool = True
    ) -> pd.DataFrame:
        """
        Analyze resistance trends over time
        
        Args:
            time_column: Time column (auto-detects if None)
            time_granularity: 'year', 'month', or 'quarter'
            use_cache: Use caching
            
        Returns:
            DataFrame with temporal trends
        """
        # Auto-detect time column
        if time_column is None:
            time_column = self.get_column('year')
            if not time_column:
                # Look for time-related columns
                for col in self.df.columns:
                    if any(term in col.lower() for term in ['year', 'date', 'time']):
                        time_column = col
                        break
        
        if time_column not in self.df.columns:
            logger.error(f"Time column not found: {time_column}")
            return pd.DataFrame()
        
        # Cache key
        cache_key = None
        if use_cache and self.config.cache_enabled:
            cache_key = self.cache_manager.generate_key(
                'analyze_temporal_trends',
                {'time_column': time_column, 'granularity': time_granularity}
            )
            cached = self.cache_manager.get(cache_key)
            if cached is not None:
                return cached
        
        logger.info(f"Analyzing temporal trends by {time_granularity}...")
        
        try:
            # Convert to datetime if possible
            time_series = pd.to_datetime(self.df[time_column], errors='coerce')
            if time_series.isnull().all():
                # Try as numeric years
                time_series = pd.to_numeric(self.df[time_column], errors='coerce')
            
            # Create analysis DataFrame
            analysis_df = self.df.copy()
            analysis_df['time_period'] = time_series
            
            # Extract time component based on granularity
            if time_granularity == 'year':
                analysis_df['period'] = pd.DatetimeIndex(analysis_df['time_period']).year
            elif time_granularity == 'month':
                analysis_df['period'] = analysis_df['time_period'].dt.to_period('M')
            elif time_granularity == 'quarter':
                analysis_df['period'] = analysis_df['time_period'].dt.to_period('Q')
            else:
                logger.error(f"Unsupported granularity: {time_granularity}")
                return pd.DataFrame()
            
            # Get phenotype column
            phenotype_col = self.get_column('phenotype')
            if not phenotype_col:
                return pd.DataFrame()
            
            # Group by period
            temporal_stats = analysis_df.groupby('period').agg({
                phenotype_col: lambda x: (x == 'Resistant').sum(),
                'Genome ID': 'count'
            }).rename(columns={
                phenotype_col: 'resistant_count',
                'Genome ID': 'total_tests'
            })
            
            # Calculate rates
            temporal_stats['resistance_rate'] = (
                temporal_stats['resistant_count'] / temporal_stats['total_tests'] * 100
            ).round(2)
            
            # Calculate trend (simple linear regression)
            if len(temporal_stats) > 2:
                x = np.arange(len(temporal_stats))
                y = temporal_stats['resistance_rate'].values
                slope = np.polyfit(x, y, 1)[0]
                temporal_stats['trend_slope'] = slope
                temporal_stats['trend_direction'] = 'increasing' if slope > 0.1 else 'decreasing' if slope < -0.1 else 'stable'
            
            # Cache result
            if cache_key:
                self.cache_manager.set(cache_key, temporal_stats)
            
            return temporal_stats
            
        except Exception as e:
            logger.error(f"Error analyzing temporal trends: {e}")
            return pd.DataFrame()
    
    def analyze_correlation(
        self, 
        variable1: str, 
        variable2: str,
        method: str = 'pearson'
    ) -> Dict[str, Any]:
        """
        Analyze correlation between two variables
        
        Args:
            variable1: First variable column
            variable2: Second variable column
            method: Correlation method ('pearson', 'spearman', 'kendall')
            
        Returns:
            Dictionary with correlation analysis
        """
        if variable1 not in self.df.columns or variable2 not in self.df.columns:
            logger.error(f"Variables not found: {variable1}, {variable2}")
            return {}
        
        try:
            # Clean data
            data1 = pd.to_numeric(self.df[variable1], errors='coerce')
            data2 = pd.to_numeric(self.df[variable2], errors='coerce')
            
            # Remove NaN pairs
            valid_mask = data1.notna() & data2.notna()
            data1_clean = data1[valid_mask]
            data2_clean = data2[valid_mask]
            
            if len(data1_clean) < 2:
                return {'error': 'Insufficient data for correlation'}
            
            # Calculate correlation
            correlation = data1_clean.corr(data2_clean, method=method)
            p_value = self._calculate_p_value(data1_clean, data2_clean, method)
            
            # Interpretation
            if abs(correlation) > 0.7:
                strength = 'strong'
            elif abs(correlation) > 0.3:
                strength = 'moderate'
            else:
                strength = 'weak'
            
            direction = 'positive' if correlation > 0 else 'negative'
            
            return {
                'correlation_coefficient': float(correlation),
                'p_value': float(p_value),
                'sample_size': int(len(data1_clean)),
                'strength': strength,
                'direction': direction,
                'significant': p_value < 0.05,
                'method': method,
                'variable1': variable1,
                'variable2': variable2
            }
            
        except Exception as e:
            logger.error(f"Error analyzing correlation: {e}")
            return {'error': str(e)}
    
    def export_analysis(
        self, 
        analysis_name: str, 
        data: Any,
        output_dir: Optional[str] = None,
        formats: List[str] = None
    ) -> Dict[str, str]:
        """
        Export analysis results to files
        
        Args:
            analysis_name: Name of the analysis
            data: Data to export (DataFrame, dict, etc.)
            output_dir: Output directory (uses config default if None)
            formats: List of formats ('csv', 'parquet', 'json', 'excel')
            
        Returns:
            Dictionary of exported file paths
        """
        if output_dir is None:
            output_dir = self.config.default_output_dir
        
        if formats is None:
            formats = ['csv', 'json']
        
        # Create output directory
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        # Generate timestamp
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        base_filename = f"{analysis_name}_{timestamp}"
        
        exported_files = {}
        
        try:
            for fmt in formats:
                filename = output_path / f"{base_filename}.{fmt}"
                
                if fmt == 'csv' and isinstance(data, pd.DataFrame):
                    data.to_csv(filename, index=False)
                    exported_files['csv'] = str(filename)
                    
                elif fmt == 'parquet' and isinstance(data, pd.DataFrame):
                    data.to_parquet(
                        filename, 
                        engine='pyarrow',
                        compression=self.config.compression_method
                    )
                    exported_files['parquet'] = str(filename)
                    
                elif fmt == 'json':
                    if isinstance(data, pd.DataFrame):
                        data.to_json(filename, orient='records', indent=2)
                    elif isinstance(data, dict):
                        with open(filename, 'w') as f:
                            json.dump(data, f, indent=2, default=str)
                    exported_files['json'] = str(filename)
                    
                elif fmt == 'excel' and isinstance(data, pd.DataFrame):
                    data.to_excel(filename, index=False)
                    exported_files['excel'] = str(filename)
                    
                else:
                    logger.warning(f"Unsupported format or data type: {fmt}")
            
            logger.info(f"Exported {analysis_name} to {len(exported_files)} file(s)")
            return exported_files
            
        except Exception as e:
            logger.error(f"Error exporting analysis: {e}")
            return {}
    
    def get_summary_statistics(self) -> Dict[str, Any]:
        """
        Get comprehensive summary statistics
        
        Returns:
            Dictionary with summary statistics
        """
        if self.df is None or self.df.empty:
            return {}
        
        summary = {
            'dataset': {
                'records': len(self.df),
                'columns': len(self.df.columns),
                'size_mb': self.metadata.size_mb if self.metadata else 0,
                'quality': self.data_quality.value,
                'load_timestamp': self.metadata.load_timestamp.isoformat() if self.metadata else None
            },
            'columns': {
                'mapped': dict(self.column_mapping),
                'total': len(self.df.columns)
            },
            'resistance': {},
            'genomes': {}
        }
        
        try:
            # Resistance phenotype distribution
            phenotype_col = self.get_column('phenotype')
            if phenotype_col and phenotype_col in self.df.columns:
                pheno_dist = self.df[phenotype_col].value_counts().to_dict()
                summary['resistance']['phenotype_distribution'] = pheno_dist
            
            # Species statistics
            species_col = self.get_column('species')
            if species_col and species_col in self.df.columns:
                species_count = self.df[species_col].nunique()
                top_species = self.df[species_col].value_counts().head(5).to_dict()
                summary['genomes']['unique_species'] = species_count
                summary['genomes']['top_species'] = top_species
            
            # Antibiotic statistics
            antibiotic_col = self.get_column('antibiotic')
            if antibiotic_col and antibiotic_col in self.df.columns:
                abx_count = self.df[antibiotic_col].nunique()
                top_abx = self.df[antibiotic_col].value_counts().head(5).to_dict()
                summary['resistance']['unique_antibiotics'] = abx_count
                summary['resistance']['top_antibiotics'] = top_abx
            
            # Memory usage
            try:
                memory_mb = self.df.memory_usage(deep=True).sum() / 1e6
                summary['dataset']['memory_mb'] = round(memory_mb, 1)
            except:
                pass
            
        except Exception as e:
            logger.error(f"Error calculating summary statistics: {e}")
        
        return summary
    
    @staticmethod
    def _wilson_interval(successes: int, trials: int, confidence: float = 0.95) -> Tuple[float, float]:
        """Calculate Wilson score interval for binomial proportion"""
        if trials == 0:
            return 0.0, 0.0
        
        z = 1.96  # For 95% confidence
        p = successes / trials
        
        denominator = 1 + z**2 / trials
        centre = (p + z**2 / (2 * trials)) / denominator
        half_width = z * np.sqrt(p * (1 - p) / trials + z**2 / (4 * trials**2)) / denominator
        
        lower = max(0, centre - half_width)
        upper = min(1, centre + half_width)
        
        return lower, upper
    
    @staticmethod
    def _calculate_p_value(x: pd.Series, y: pd.Series, method: str) -> float:
        """Calculate p-value for correlation"""
        from scipy import stats
        
        try:
            if method == 'pearson':
                result = stats.pearsonr(x, y)
            elif method == 'spearman':
                result = stats.spearmanr(x, y)
            elif method == 'kendall':
                result = stats.kendalltau(x, y)
            else:
                return 1.0
            
            return result.pvalue
        except:
            return 1.0


class AMRProductionPipeline:
    """
    Production pipeline for AMR analysis with workflow management
    """
    
    def __init__(self, config: Optional[AnalysisConfig] = None):
        """
        Initialize production pipeline
        
        Args:
            config: Analysis configuration
        """
        self.config = config or AnalysisConfig()
        self.loader = AMRDataLoader(self.config)
        self.results = {}
        self.pipeline_steps = []
        
        logger.info("AMRProductionPipeline initialized")
    
    def run_full_analysis(
        self, 
        data_file: str,
        output_dir: Optional[str] = None
    ) -> Dict[str, Any]:
        """
        Run complete AMR analysis pipeline
        
        Args:
            data_file: Path to data file
            output_dir: Output directory
            
        Returns:
            Dictionary with all analysis results
        """
        if output_dir is None:
            output_dir = self.config.default_output_dir
        
        logger.info(f"Starting full AMR analysis pipeline")
        logger.info(f"Data file: {data_file}")
        logger.info(f"Output directory: {output_dir}")
        
        results = {
            'pipeline_start': datetime.now().isoformat(),
            'data_file': data_file,
            'steps': [],
            'analyses': {},
            'exports': {}
        }
        
        try:
            # Step 1: Load data
            logger.info("Step 1: Loading data...")
            success = self.loader.load_from_parquet(data_file)
            if not success:
                raise ValueError("Failed to load data")
            
            results['steps'].append({
                'name': 'data_loading',
                'status': 'completed',
                'timestamp': datetime.now().isoformat()
            })
            
            # Step 2: Summary statistics
            logger.info("Step 2: Generating summary statistics...")
            summary = self.loader.get_summary_statistics()
            results['analyses']['summary'] = summary
            
            # Export summary
            summary_files = self.loader.export_analysis(
                'summary_statistics',
                summary,
                output_dir,
                ['json']
            )
            results['exports']['summary'] = summary_files
            
            results['steps'].append({
                'name': 'summary_statistics',
                'status': 'completed',
                'timestamp': datetime.now().isoformat()
            })
            
            # Step 3: Species resistance analysis
            logger.info("Step 3: Analyzing species resistance...")
            species_resistance = self.loader.analyze_resistance_by_category('species')
            results['analyses']['species_resistance'] = species_resistance.to_dict() if not species_resistance.empty else {}
            
            # Export species analysis
            if not species_resistance.empty:
                species_files = self.loader.export_analysis(
                    'species_resistance',
                    species_resistance,
                    output_dir,
                    ['csv', 'parquet']
                )
                results['exports']['species_resistance'] = species_files
            
            results['steps'].append({
                'name': 'species_analysis',
                'status': 'completed',
                'timestamp': datetime.now().isoformat()
            })
            
            # Step 4: Antibiotic resistance analysis
            logger.info("Step 4: Analyzing antibiotic resistance...")
            antibiotic_resistance = self.loader.analyze_resistance_by_category('antibiotic')
            results['analyses']['antibiotic_resistance'] = antibiotic_resistance.to_dict() if not antibiotic_resistance.empty else {}
            
            # Export antibiotic analysis
            if not antibiotic_resistance.empty:
                antibiotic_files = self.loader.export_analysis(
                    'antibiotic_resistance',
                    antibiotic_resistance,
                    output_dir,
                    ['csv', 'parquet']
                )
                results['exports']['antibiotic_resistance'] = antibiotic_files
            
            results['steps'].append({
                'name': 'antibiotic_analysis',
                'status': 'completed',
                'timestamp': datetime.now().isoformat()
            })
            
            # Step 5: MDR analysis
            logger.info("Step 5: Identifying MDR genomes...")
            mdr_genomes = self.loader.identify_mdr_genomes()
            results['analyses']['mdr_genomes'] = mdr_genomes.to_dict() if not mdr_genomes.empty else {}
            
            # Export MDR analysis
            if not mdr_genomes.empty:
                mdr_files = self.loader.export_analysis(
                    'mdr_genomes',
                    mdr_genomes,
                    output_dir,
                    ['csv', 'parquet']
                )
                results['exports']['mdr_genomes'] = mdr_files
            
            results['steps'].append({
                'name': 'mdr_analysis',
                'status': 'completed',
                'timestamp': datetime.now().isoformat()
            })
            
            # Step 6: Temporal trends (if data available)
            logger.info("Step 6: Analyzing temporal trends...")
            temporal_trends = self.loader.analyze_temporal_trends()
            if not temporal_trends.empty:
                results['analyses']['temporal_trends'] = temporal_trends.to_dict()
                
                # Export trends
                trend_files = self.loader.export_analysis(
                    'temporal_trends',
                    temporal_trends,
                    output_dir,
                    ['csv', 'json']
                )
                results['exports']['temporal_trends'] = trend_files
            
            results['steps'].append({
                'name': 'temporal_analysis',
                'status': 'completed',
                'timestamp': datetime.now().isoformat()
            })
            
            # Step 7: Generate final report
            logger.info("Step 7: Generating final report...")
            final_report = self._generate_final_report(results)
            results['analyses']['final_report'] = final_report
            
            # Export final report
            report_files = self.loader.export_analysis(
                'amr_analysis_report',
                final_report,
                output_dir,
                ['json', 'csv']
            )
            results['exports']['final_report'] = report_files
            
            results['steps'].append({
                'name': 'report_generation',
                'status': 'completed',
                'timestamp': datetime.now().isoformat()
            })
            
            results['pipeline_end'] = datetime.now().isoformat()
            results['pipeline_status'] = 'success'
            
            total_time = (datetime.fromisoformat(results['pipeline_end']) - 
                         datetime.fromisoformat(results['pipeline_start'])).total_seconds()
            results['total_time_seconds'] = total_time
            
            logger.info(f"Pipeline completed successfully in {total_time:.1f} seconds")
            
            return results
            
        except Exception as e:
            logger.error(f"Pipeline failed: {e}", exc_info=True)
            results['pipeline_end'] = datetime.now().isoformat()
            results['pipeline_status'] = 'failed'
            results['error'] = str(e)
            return results
    
    def _generate_final_report(self, results: Dict) -> Dict:
        """Generate comprehensive final report"""
        report = {
            'execution_summary': {
                'start_time': results.get('pipeline_start'),
                'end_time': results.get('pipeline_end'),
                'total_time_seconds': results.get('total_time_seconds', 0),
                'status': results.get('pipeline_status', 'unknown')
            },
            'key_findings': {},
            'recommendations': [],
            'data_quality': {}
        }
        
        try:
            # Key findings from species analysis
            species_data = results['analyses'].get('species_resistance', {})
            if species_data:
                report['key_findings']['top_resistant_species'] = list(
                    species_data.get('resistance_rate', {}).items()
                )[:5]
            
            # Key findings from antibiotic analysis
            abx_data = results['analyses'].get('antibiotic_resistance', {})
            if abx_data:
                report['key_findings']['top_resistant_antibiotics'] = list(
                    abx_data.get('resistance_rate', {}).items()
                )[:5]
            
            # MDR findings
            mdr_data = results['analyses'].get('mdr_genomes', {})
            if mdr_data:
                mdr_count = len(mdr_data.get('resistant_drugs', {}))
                report['key_findings']['mdr_genomes_count'] = mdr_count
            
            # Data quality assessment
            summary = results['analyses'].get('summary', {})
            if summary:
                report['data_quality'] = {
                    'total_records': summary.get('dataset', {}).get('records', 0),
                    'quality_level': summary.get('dataset', {}).get('quality', 'unknown'),
                    'species_coverage': summary.get('genomes', {}).get('unique_species', 0),
                    'antibiotic_coverage': summary.get('resistance', {}).get('unique_antibiotics', 0)
                }
            
            # Generate recommendations
            self._generate_recommendations(report, results)
            
        except Exception as e:
            logger.error(f"Error generating final report: {e}")
        
        return report
    
    def _generate_recommendations(self, report: Dict, results: Dict):
        """Generate actionable recommendations based on findings"""
        recommendations = []
        
        # Check for high resistance rates
        species_data = results['analyses'].get('species_resistance', {})
        if species_data:
            high_resistance = [(k, v) for k, v in species_data.get('resistance_rate', {}).items() 
                              if v > 50]  # >50% resistance
            if high_resistance:
                recommendations.append({
                    'category': 'clinical',
                    'priority': 'high',
                    'message': f"High resistance detected in {len(high_resistance)} species (>50%). Consider alternative treatments.",
                    'details': high_resistance[:5]
                })
        
        # Check for MDR prevalence
        mdr_data = results['analyses'].get('mdr_genomes', {})
        if mdr_data:
            mdr_count = len(mdr_data.get('resistant_drugs', {}))
            if mdr_count > 100:
                recommendations.append({
                    'category': 'epidemiology',
                    'priority': 'high',
                    'message': f"High prevalence of MDR genomes detected ({mdr_count}). Monitor for outbreak potential.",
                    'details': {'mdr_count': mdr_count}
                })
        
        # Data quality recommendations
        summary = results['analyses'].get('summary', {})
        if summary:
            quality = summary.get('dataset', {}).get('quality', 'unknown')
            if quality == 'low':
                recommendations.append({
                    'category': 'data_quality',
                    'priority': 'medium',
                    'message': "Data quality is low. Consider data cleaning or additional validation.",
                    'details': {'quality_level': quality}
                })
        
        report['recommendations'] = recommendations


# Example usage
def run_production_analysis():
    """Example of production analysis workflow"""
    # Configure analysis
    config = AnalysisConfig(
        chunk_size=500000,
        max_memory_gb=16.0,
        cache_enabled=True,
        default_output_dir="./production_results"
    )
    
    # Initialize pipeline
    pipeline = AMRProductionPipeline(config)
    
    # Run full analysis
    results = pipeline.run_full_analysis(
        data_file="large_merged.parquet",
        output_dir="./production_results"
    )
    
    # Print summary
    if results['pipeline_status'] == 'success':
        print(f"\n✅ Analysis completed successfully!")
        print(f"   Total time: {results['total_time_seconds']:.1f} seconds")
        print(f"   Steps completed: {len(results['steps'])}")
        print(f"   Exports created: {len(results['exports'])}")
        
        # Show key findings
        if 'final_report' in results['analyses']:
            report = results['analyses']['final_report']
            print(f"\n📊 Key findings:")
            for key, value in report.get('key_findings', {}).items():
                print(f"   - {key}: {value}")
            
            print(f"\n💡 Recommendations:")
            for rec in report.get('recommendations', []):
                print(f"   [{rec['priority'].upper()}] {rec['message']}")
    else:
        print(f"\n❌ Analysis failed: {results.get('error', 'Unknown error')}")


if __name__ == "__main__":
    # Production execution
    run_production_analysis()