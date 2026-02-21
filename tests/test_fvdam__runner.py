# tests/test_fvdam_runner.py
import unittest
from unittest.mock import patch, MagicMock
from app.grass_mass_binary.src.fvdam_runner import run_demo

class TestFVdamRunner(unittest.TestCase):
    
    @patch('app.grass_mass_binary.src.fvdam_runner.run_job')
    @patch('app.grass_mass_binary.src.fvdam_runner.RingPlacer')
    @patch('app.grass_mass_binary.src.fvdam_runner.get_random_id')
    def test_successful_run(self, mock_id, mock_placer, mock_run_job):
        # Setup mocks
        mock_id.return_value = "test123"
        mock_run_job.return_value = "simulation_output"
        
        # Call function
        result = run_demo(percentage=10, sub_job_id=5)
        
        # Assertions
        self.assertEqual(result['status'], 'success')
        self.assertEqual(result['job_id'], 'test123')
        self.assertIsInstance(result['mean_radius'], float)
        self.assertIsInstance(result['std_dev_radius'], float)
        self.assertEqual(result['output'], 'simulation_output')
    
    @patch('app.grass_mass_binary.src.fvdam_runner.run_job')
    def test_failed_run(self, mock_run_job):
        # Setup mock to always fail
        mock_run_job.return_value = None
        
        # Call function
        result = run_demo(percentage=10)
        
        # Assertions
        self.assertEqual(result['status'], 'failed')
        self.assertIn('failed after max attempts', result['message'])
    
    def test_input_validation(self):
        # Test invalid percentage
        with self.assertRaises(ValueError):
            run_demo(percentage=-5)  # Negative percentage should raise error
            
        # Test invalid sub_job_id
        with self.assertRaises(IndexError):
            run_demo(percentage=10, sub_job_id=200)  # Out of bounds

if __name__ == '__main__':
    unittest.main()